"""T17-T18 (pre-registered, PREREGISTRATION.md addendum 5, commit 23eb437).
Usage: python t17_18.py APOGEE_FROM_PROJECT H03_SAMPLE GALAH_LPV DR19_NOFLAG LPV_CACHE_V10 XP_GALAH_DR19 OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta, arrays, EDGES  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.logit import fit_logit, design, robust_cov  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
ap, h03, glpv, d19, c19, xpf, outp = sys.argv[1:8]
out = {}
s = pd.read_parquet(ap); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["PA"] = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
G = pd.read_parquet(h03); G["PA"] = arrays(G.source_id, pd.read_parquet(glpv))
N = pd.read_parquet(d19); N["sid"] = N.sid.astype(np.int64); N["PA"] = arrays(N.sid, pd.read_parquet(c19))
N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
S = {"APOGEE": A, "GALAH": G, "DR19_prereg": N[~N.flagged], "DR19_noflag": N}

def cls(P, Am):
    ok = np.isfinite(P) & np.isfinite(Am) & (P > 0)
    if not ok.any(): return np.nan
    P, Am = P[ok], Am[ok]; j = np.argmax(Am)
    return float((Am[j] < 0.35) and (Am[j] < 1e-7 * P[j] ** 2.5))

def mats(D):
    L = max([len(np.atleast_1d(p)) for p, _ in D.PA] + [1])
    P = np.full((len(D), L), np.nan); Am = np.full((len(D), L), np.nan)
    for i, (p, a) in enumerate(D.PA):
        p = np.asarray(p, float); a = np.asarray(a, float); P[i, :len(p)] = p; Am[i, :len(a)] = a
    return P, Am

def draws(P, Am, sA, sP, M, rng):
    Y = np.empty((M, len(P)))
    for m in range(M):
        Ap = Am * np.exp(rng.normal(0, sA, Am.shape)); Pp = P * np.exp(rng.normal(0, sP, P.shape))
        Ap2 = np.where(np.isfinite(Ap) & np.isfinite(Pp) & (Pp > 0), Ap, -np.inf)
        j = np.argmax(Ap2, axis=1); a = Ap2[np.arange(len(P)), j]; p = Pp[np.arange(len(P)), j]
        Y[m] = ((a < 0.35) & (a < 1e-7 * p ** 2.5)).astype(float)
    return Y

def fit_y(D, y):
    lab = np.unique(np.digitize(D.MKs, EDGES), return_inverse=True)[1]
    X, n, _ = design(D.assign(yy=y), ["FE"], bins=lab); r = fit_logit(X, y, n); b, se = r.coef("FE"); return r, np.asarray(X, float), n, b, se

def meta(b, s):
    from scipy import stats
    b, s = np.array(b), np.array(s); w = 1 / s**2; k = len(b); m = (w*b).sum()/w.sum(); Q = (w*(b-m)**2).sum()
    tau2 = max(0.0, (Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); ws = 1/(s**2+tau2); mr = (ws*b).sum()/ws.sum(); ser = 1/np.sqrt(ws.sum())
    hk = max(np.sqrt((ws*(b-mr)**2).sum()/((k-1)*ws.sum())), ser); tq = stats.t.ppf(0.975, k-1)
    return {"common": [float(m), float(1/np.sqrt(w.sum()))], "Q": float(Q), "random": [float(mr), float(ser)], "HK 95%": [float(mr-tq*hk), float(mr+tq*hk)]}

t17 = {}
settings = [("primary sA=0.2 sP=0.1", 0.2, 0.1), ("sA=0.1 sP=0.05", 0.1, 0.05), ("sA=0.3 sP=0.1", 0.3, 0.1), ("sA=0.2 sP=0.05", 0.2, 0.05)]
for k, D in S.items():
    D = D.dropna(subset=["MKs", "FE"]).reset_index(drop=True)
    P, Am = mats(D); y0 = D.y.astype(float).to_numpy() if "y" in D else D.lsp_dom.astype(float).to_numpy()
    rec = np.array([cls(*pa) for pa in zip(P, Am)])
    r0 = beta(D.assign(y=y0)); res = {"n": int(len(D)), "label beta": r0, "recomputed class != label": int(np.nansum(rec != y0)), "no arrays": int(np.isnan(rec).sum())}
    for lab, sA, sP in settings:
        rng = np.random.default_rng(17); Y = draws(P, Am, sA, sP, 200, rng)
        nofit = np.isnan(rec); Y[:, nofit] = y0[nofit]
        bs, ses, nfail = [], [], 0
        for m in range(200):
            try:
                _, _, _, b, se = fit_y(D, Y[m]); bs.append(b); ses.append(se)
            except np.linalg.LinAlgError:
                nfail += 1  # singular design (separated luminosity bin) in this draw; deviation noted in the report
        bs, ses = np.array(bs), np.array(ses); V = (ses**2).mean() + (1 + 1/len(bs)) * bs.var(ddof=1)
        p = Y.mean(0); r, X, n, b, se = fit_y(D, p); C = robust_cov(X, p, r.beta); kk = n.index("FE")
        res[lab] = {"failed draws": nfail, "MI beta": float(bs.mean()), "MI se": float(np.sqrt(V)), "between-draw sd": float(bs.std(ddof=1)),
                    "soft-label beta": float(b), "soft-label CR1 se": float(np.sqrt(C[kk, kk])),
                    "frac 0.05<p<0.95": float(((p > 0.05) & (p < 0.95)).mean()), "mean p": float(p.mean()), "label mean": float(y0.mean())}
        print(k, lab, res[lab]["MI beta"], res[lab]["MI se"], flush=True)
    t17[k] = res
for lab, *_ in settings:
    for dr in ("DR19_prereg", "DR19_noflag"):
        ks = ["APOGEE", "GALAH", dr]
        t17[f"combination {lab} with {dr}"] = meta([t17[x][lab]["MI beta"] for x in ks], [t17[x][lab]["MI se"] for x in ks])
    t17[f"label combination with DR19_prereg"] = meta([t17[x]["label beta"]["beta"] for x in ["APOGEE", "GALAH", "DR19_prereg"]], [t17[x]["label beta"]["se"] for x in ["APOGEE", "GALAH", "DR19_prereg"]])
out["T17"] = t17

# T18
t18 = {}
fb = N.flag_bad.astype(bool); ff = N.fe_h_flags.fillna(0) != 0
for lab, keep in [("no flags", np.ones(len(N), bool)), ("flag_bad only removed", ~fb), ("fe_h_flags only removed", ~ff), ("both removed (pre-registered)", ~(fb | ff))]:
    t18[f"(a) {lab}"] = beta(N[keep])
X = pd.read_parquet(xpf); xp = dict(zip(X.sid.astype(np.int64), X.mh_xgboost)); N["XP"] = N.sid.map(xp)
N["d"] = N.FE - N.XP; tb = [3200, 3500, 3800, 4500]; N["tb"] = pd.cut(N.TEFF, tb)
def rmad(x): x = x.dropna(); return float(1.4826 * np.median(np.abs(x - x.median()))) if len(x) > 3 else float("nan")
bb = {}
for t, g in N.groupby("tb", observed=True):
    u, f = g[~g.flagged], g[g.flagged]
    bb[str(t)] = {"n unflagged": int(u.d.notna().sum()), "n flagged": int(f.d.notna().sum()), "rMAD unflagged": rmad(u.d), "rMAD flagged": rmad(f.d),
                  "median unflagged": float(u.d.median()), "median flagged": float(f.d.median()) if f.d.notna().any() else None}
N["dc"] = N.d - N.groupby("tb", observed=True).d.transform(lambda x: x[~N.loc[x.index, "flagged"]].median())
ov = {"rMAD unflagged": rmad(N.dc[~N.flagged]), "rMAD flagged": rmad(N.dc[N.flagged]), "median offset flagged (bin-centred)": float(N.dc[N.flagged].median())}
ov["ratio"] = ov["rMAD flagged"] / ov["rMAD unflagged"]
rule = "flags mark bad [Fe/H]; flagged (pre-registered) value preferred" if (ov["ratio"] > 1.5 or abs(ov["median offset flagged (bin-centred)"]) > 0.15) else \
       ("flags do not mark bad [Fe/H]; flag-free value preferred" if ov["ratio"] < 1.2 else "undecided")
t18["(b) per Teff bin"] = bb; t18["(b) overall"] = ov; t18["(b) verdict by pre-registered rule"] = rule
off = N[~N.flagged].groupby("tb", observed=True).d.median()
N["FEx"] = np.where(N.flagged, N.XP + N.tb.map(off).astype(float), N.FE)
t18["(c) flagged stars' [Fe/H] replaced by XP+offset"] = beta(N.dropna(subset=["FEx"]).assign(FE=lambda d: d.FEx))
Nn = N.assign(fl=N.flagged.astype(float), yfl=lambda d: d.y * d.flagged.astype(float), FEfl=lambda d: d.FE * d.flagged.astype(float))
t18["(d) flag-free with flagged, FE x flagged (beta FE for unflagged)"] = beta(Nn, covs=("FE", "fl", "FEfl"))
t18["(d) coefficient FE x flagged"] = beta(Nn, covs=("FE", "fl", "FEfl"), name="FEfl")
t18["(e) only flag_bad & Teff<3500 removed"] = beta(N[~(fb & (N.TEFF < 3500))])
t18["(e) only flag_bad & Teff>=3500 removed"] = beta(N[~(fb & (N.TEFF >= 3500))])
t18["flagged stars: n, LSP fraction, median FE, median Teff"] = [int(N.flagged.sum()), float(N.y[N.flagged].mean()), float(N.FE[N.flagged].median()), float(N.TEFF[N.flagged].median())]
t18["unflagged: LSP fraction, median FE, median Teff"] = [float(N.y[~N.flagged].mean()), float(N.FE[~N.flagged].median()), float(N.TEFF[~N.flagged].median())]
out["T18"] = t18
json.dump(out, open(outp, "w"), indent=1, default=float); print(json.dumps(out["T18"], indent=1, default=float))
