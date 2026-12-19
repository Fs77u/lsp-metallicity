"""Pre-registered pulsation-regime switch test (PREREG.md, frozen in commit bcc21b3 on claude/lsp-theory-prereg).

Usage:
  python switch_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR            # GALAH + DR19 (no flags) [+ DR19 flags variant]
  python switch_test.py REPO_AUDIT_DIR --apogee BUILD_FRESH.parquet OUT_DIR   # hold-out (same rules, run later)
REPO_AUDIT_DIR = <repo>/audit (for auditlib, t_common).
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import optimize, stats

AUD = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(AUD)); sys.path.insert(0, str(AUD / "referee5"))
from t_common import beta, ivw, apuls, EDGES  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402

RNG = np.random.default_rng(20261219)
NSIM = 500
SPLIT = 0.03


# ---------- loading ----------
def attach(D, sids, L):
    m = {int(s): (f, a) for s, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude)}
    PA = [split_fourier(*m[int(s)])[:2] if int(s) in m else (np.array([]), np.array([])) for s in sids]
    v = [apuls(pa) for pa in PA]
    D = D.copy(); D["Ap"] = [a for a, _ in v]; D["Al"] = [b for _, b in v]
    D["hasL"] = np.isfinite(D.Al) & (D.Al > 0)
    D["has_fourier"] = [len(p[0]) > 0 for p in PA]
    return D


def load_main(inp):
    inp = Path(inp)
    G = pd.read_parquet(inp / "h03_sample.parquet").rename(columns={"teff": "TEFF"})
    G["sid"] = G.gaiadr3_source_id.astype(np.int64)
    G = attach(G, G.source_id, pd.read_parquet(inp / "galah_lpv.parquet"))
    N = pd.read_parquet(inp / "dr19_new_noflag_with_aspcap.parquet"); N["sid"] = N.sid.astype(np.int64)
    N = attach(N, N.sid, pd.read_parquet(inp / "lpv_cache_v10.parquet"))
    N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
    dup = set(G.sid) & set(N.sid)
    N = N[~N.sid.isin(dup)]
    return {"GALAH": G, "DR19_noflag": N, "DR19_flags": N[~N.flagged]}, len(dup)


def load_apogee(bf):
    from auditlib.sample import base_cuts
    s = pd.read_parquet(bf); s = s[s.score_lpv >= 3]
    A = base_cuts(s).rename(columns={"FE_H": "FE"})
    PA = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
    v = [apuls(pa) for pa in PA]; A["Ap"] = [a for a, _ in v]; A["Al"] = [b for _, b in v]
    A["hasL"] = np.isfinite(A.Al) & (A.Al > 0); A["has_fourier"] = [len(p[0]) > 0 for p in PA]
    return {"APOGEE": A}


# ---------- estimators ----------
def binlab(mks):
    return np.unique(np.digitize(mks, EDGES), return_inverse=True)[1]


def ols(d, ycol, covs, name):
    d = d.dropna(subset=["MKs", ycol, *covs])
    if len(d) < 30:
        return {"n": int(len(d)), "coef": np.nan, "se": np.nan}
    lab = binlab(d.MKs.to_numpy())
    X = np.column_stack([np.eye(lab.max() + 1)[lab]] + [d[c].to_numpy(float) for c in covs])
    keep = X.any(0); X = X[:, keep]
    y = d[ycol].to_numpy(float)
    XtX = np.linalg.pinv(X.T @ X); b = XtX @ X.T @ y; e = y - X @ b
    n, k = X.shape
    V = XtX @ (X.T * e ** 2) @ X @ XtX * n / max(n - k, 1)  # HC1
    j = X.shape[1] - len(covs) + covs.index(name)
    return {"n": int(n), "coef": float(b[j]), "se": float(np.sqrt(V[j, j]))}


def comb(rs):
    rs = [r for r in rs if np.isfinite(r.get("coef", np.nan)) and r["se"] > 0]
    if not rs:
        return {"coef": np.nan, "se": np.nan, "sig": np.nan}
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["coef"] for r in rs])
    m = float((w * b).sum() / w.sum()); se = float(1 / np.sqrt(w.sum()))
    return {"coef": m, "se": se, "sig": m / se, "k": len(rs)}


def diff(a, b):  # a - b
    d = a["coef"] - b["coef"]; se = float(np.hypot(a["se"], b["se"]))
    return {"coef": float(d), "se": se, "sig": float(d / se) if se > 0 else np.nan}


def regimes(D):
    return {"W": D[(D.Ap > 0) & (D.Ap < SPLIT)], "S": D[D.Ap >= SPLIT], "L0": D[D.Ap == 0], "Apos": D[D.Ap > 0]}


# ---------- selection model ----------
def threshold_fn(samples):
    P = pd.concat([D[(D.Ap > 0) & D.hasL][["Ap", "Al"]] for D in samples])
    la = np.log10(P.Ap.to_numpy()); ll = np.log10(P.Al.to_numpy())
    q = np.quantile(la, np.linspace(0, 1, 9))
    xs, ts = [], []
    for lo, hi in zip(q[:-1], q[1:]):
        m = (la >= lo) & (la <= hi)
        xs.append(np.median(la[m])); ts.append(np.quantile(ll[m], 0.05))
    xs, ts = np.array(xs), np.array(ts)
    return (lambda ap: np.interp(np.log10(np.asarray(ap, float)), xs, ts)), {"log_Apuls_centres": xs.tolist(), "log_t": ts.tolist()}


def trunc_fit(d, tfun):
    """Truncated-normal ML: log A* = a(bin) + g FE + e, observed only if log A* > t(A_puls)."""
    d = d.dropna(subset=["MKs", "FE"])
    lab = binlab(d.MKs.to_numpy()); nb = lab.max() + 1
    y = np.log10(d.Al.to_numpy()); fe = d.FE.to_numpy(); t = tfun(d.Ap.to_numpy())
    X = np.column_stack([np.eye(nb)[lab], fe])
    b0, *_ = np.linalg.lstsq(X, y, rcond=None); s0 = np.std(y - X @ b0)

    def nll(p):
        b, ls = p[:-1], p[-1]; s = np.exp(ls); mu = X @ b
        return -(stats.norm.logpdf(y, mu, s) - stats.norm.logsf(t, mu, s)).sum()
    r = optimize.minimize(nll, np.r_[b0, np.log(s0)], method="L-BFGS-B")
    try:
        H = optimize.approx_fprime(r.x, lambda p: optimize.approx_fprime(p, nll, 1e-5), 1e-5)
        se_g = float(np.sqrt(np.linalg.inv((H + H.T) / 2)[nb, nb]))
    except Exception:  # noqa: BLE001
        se_g = np.nan
    bins_present = np.unique(np.digitize(d.MKs.to_numpy(), EDGES))
    a = dict(zip(bins_present.tolist(), r.x[:nb].tolist()))
    return {"g": float(r.x[nb]), "g_se": se_g, "s": float(np.exp(r.x[-1])), "a": a, "converged": bool(r.success), "n": int(len(d))}


def simulate_S(S, model, tfun, nsim=NSIM):
    S = S.dropna(subset=["MKs", "FE"]).copy()
    bidx = np.digitize(S.MKs.to_numpy(), EDGES)
    amean = np.mean(list(model["a"].values()))
    a = np.array([model["a"].get(int(k), amean) for k in bidx])
    mu = a + model["g"] * S.FE.to_numpy(); t = tfun(S.Ap.to_numpy())
    out = []
    for _ in range(nsim):
        la = mu + RNG.normal(0, model["s"], len(S))
        k = la > t
        sub = S[k].assign(Al=10 ** la[k])
        out.append(ols(sub.assign(lAl=np.log10(sub.Al)), "lAl", ["FE"], "FE")["coef"])
    out = np.array(out); out = out[np.isfinite(out)]
    return {"mean": float(out.mean()), "sd": float(out.std()), "nsim": int(len(out))}


# ---------- main ----------
def run(S_all, primary, tsamples):
    res = {"n": {k: int(len(v)) for k, v in S_all.items()}}
    # sanity: y vs (A_LSP > A_puls)
    res["sanity_y_matches_dominance"] = {k: float(np.mean(v.y.astype(bool) == (v.hasL & (v.Al.fillna(0) > v.Ap)))) for k, v in S_all.items()}
    res["regime_counts"] = {k: {r: [int(len(d)), int(d.hasL.sum())] for r, d in regimes(v).items()} for k, v in S_all.items()}
    tfun, tinfo = threshold_fn(tsamples); res["threshold"] = tinfo
    P1, P2, P3, S1, P4, TR = {}, {}, {}, {}, {}, {}
    for k, D in S_all.items():
        R = regimes(D); D2 = {r: d.assign(lAl=np.log10(d.Al.where(d.hasL)), lAp=np.log10(d.Ap.where(d.Ap > 0))) for r, d in R.items()}
        P1[k] = {"gamma_W": ols(D2["W"][D2["W"].hasL], "lAl", ["FE"], "FE"),
                 "gamma_S": ols(D2["S"][D2["S"].hasL], "lAl", ["FE"], "FE"),
                 "gamma_L0": ols(D2["L0"][D2["L0"].hasL], "lAl", ["FE"], "FE")}
        A = D2["Apos"][D2["Apos"].hasL].assign(FExlAp=lambda x: x.FE * x.lAp)
        P1[k]["kappa"] = ols(A, "lAl", ["FE", "lAp", "FExlAp"], "FExlAp")
        P2[k] = {r: ols(D2[r], "lAp", ["FE"], "FE") for r in ("W", "S", "Apos")}
        P3[k] = {r: beta(R[r].assign(yL=R[r].hasL.astype(float)), y="yL") for r in ("W", "S")}
        m = trunc_fit(D2["W"][D2["W"].hasL], tfun)
        mS = trunc_fit(D2["S"][D2["S"].hasL], tfun)
        TR[k] = {"W": m, "S": mS}
        S1[k] = simulate_S(D2["S"], m, tfun)
        # P4 common support
        W_, S_ = D2["W"][D2["W"].hasL], D2["S"][D2["S"].hasL]
        bw = pd.Series(np.digitize(W_.MKs, EDGES)).value_counts(); bs = pd.Series(np.digitize(S_.MKs, EDGES)).value_counts()
        ok = [b for b in bw.index if bw[b] >= 20 and bs.get(b, 0) >= 20]
        P4[k] = {"bins": [int(b) for b in ok],
                 "gamma_W": ols(W_[np.isin(np.digitize(W_.MKs, EDGES), ok)], "lAl", ["FE"], "FE"),
                 "gamma_S": ols(S_[np.isin(np.digitize(S_.MKs, EDGES), ok)], "lAl", ["FE"], "FE")}
    res.update(P1=P1, P2=P2, P3=P3, S1=S1, P4=P4, truncated_fits=TR)

    # combined decisions over the primary surveys
    def C(f):
        return comb([f(k) for k in primary])
    gW = C(lambda k: P1[k]["gamma_W"]); gS = C(lambda k: P1[k]["gamma_S"])
    dSW = diff(gS, gW)
    obs_minus_sim = comb([{"coef": P1[k]["gamma_S"]["coef"] - S1[k]["mean"],
                           "se": float(np.hypot(P1[k]["gamma_S"]["se"], S1[k]["sd"]))} for k in primary])
    kap = C(lambda k: P1[k]["kappa"])
    dl = C(lambda k: P2[k]["Apos"])
    p3W = comb([{"coef": P3[k]["W"]["beta"], "se": P3[k]["W"]["se"]} for k in primary])
    p3S = comb([{"coef": P3[k]["S"]["beta"], "se": P3[k]["S"]["se"]} for k in primary])
    trW = comb([{"coef": TR[k]["W"]["g"], "se": TR[k]["W"]["g_se"]} for k in primary])
    trS = comb([{"coef": TR[k]["S"]["g"], "se": TR[k]["S"]["g_se"]} for k in primary])
    if gW["sig"] <= -3 and dSW["sig"] >= 2 and obs_minus_sim["sig"] >= 2:
        v = "SUPPORTED"
    elif gW["sig"] <= -3 and abs(obs_minus_sim["sig"]) < 2:
        v = "MASKING EXPLAINS IT"
    elif dSW["sig"] < 1 or gW["sig"] > -2:
        v = "NO SWITCH IN THE LSP ITSELF"
    else:
        v = "INCONCLUSIVE"
    p2v = "contributes" if dl["sig"] >= 3 else ("ruled out as main cause" if dl["sig"] < 1 else "in between")
    res["combined"] = {"surveys": primary, "gamma_W": gW, "gamma_S": gS, "gamma_S_minus_W": dSW,
                       "gamma_S_obs_minus_sim": obs_minus_sim, "kappa": kap, "P2_delta_all": dl,
                       "P3_W": p3W, "P3_S": p3S, "P3_S_minus_W": diff(p3S, p3W),
                       "truncated_W": trW, "truncated_S": trS, "truncated_S_minus_W": diff(trS, trW),
                       "verdict_P1": v, "verdict_P2": p2v}
    # P4 robustness
    p4W = C(lambda k: P4[k]["gamma_W"]); p4S = C(lambda k: P4[k]["gamma_S"])
    fl = diff(P1.get("DR19_flags", P1[primary[-1]])["gamma_S"], P1.get("DR19_flags", P1[primary[-1]])["gamma_W"])
    flc = diff(comb([P1[primary[0]]["gamma_S"], P1.get("DR19_flags", P1[primary[-1]])["gamma_S"]]),
               comb([P1[primary[0]]["gamma_W"], P1.get("DR19_flags", P1[primary[-1]])["gamma_W"]]))
    res["P4_combined"] = {"common_support_S_minus_W": diff(p4S, p4W), "DR19_flags_alone_S_minus_W": fl,
                          "GALAH+DR19flags_S_minus_W": flc,
                          "robust": bool(v == "SUPPORTED" and diff(p4S, p4W)["sig"] >= 1.5 and flc["sig"] >= 1.5)}
    return res


if __name__ == "__main__":
    if sys.argv[2] == "--apogee":
        S_all = load_apogee(sys.argv[3]); outd = Path(sys.argv[4]); primary = ["APOGEE"]; ndup = 0
    else:
        S_all, ndup = load_main(sys.argv[2]); outd = Path(sys.argv[3]); primary = ["GALAH", "DR19_noflag"]
    outd.mkdir(parents=True, exist_ok=True)
    tsamples = [S_all[k] for k in primary]
    res = run(S_all, primary, tsamples); res["n_duplicates_removed_from_DR19"] = ndup
    name = "results_apogee.json" if primary == ["APOGEE"] else "results_main.json"
    (outd / name).write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res["combined"], indent=1, default=float)); print(json.dumps(res["P4_combined"], indent=1, default=float))
