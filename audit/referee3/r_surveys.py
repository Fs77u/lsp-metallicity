"""R1 (luminosity definition), R2 (Berkson-type amplitude-cut null), R4 (parallax dilution), R5 (SIMEX), R6 (spurious periods).
Pre-registered in audit/referee3/PREREGISTRATION.md (commit 153dd93).
Usage: python r_surveys.py DR17_FRESH GALAH_LPV GALAH_H03_SAMPLE DR19_NEW_NOFLAG_SAMPLE DR19_NOFLAG_LPV_CACHE DR19_ASPCAP_SLIM OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, patsy
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier, classify  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

b17, glpv, gs, d19, c19, asp, outp = sys.argv[1:8]
rng = np.random.default_rng(20261219)


def labs(x, w=0.25):
    e = np.arange(np.nanmin(x) - 1e-6, np.nanmax(x) + w, w)
    return np.unique(np.digitize(x, e), return_inverse=True)[1]


def fit(dd, L="MKs", fe="FE", y="y", extra=()):
    dd = dd[np.isfinite(dd[L].to_numpy(float)) & np.isfinite(dd[fe].to_numpy(float))]
    try:
        X, n, _ = design(dd, [fe, *extra], bins=labs(dd[L].to_numpy(float)))
        r = fit_logit(X, dd[y].to_numpy(float), n)
        b, se = r.coef(fe)
    except Exception:
        b, se = np.nan, np.nan
    return {"n": int(len(dd)), "beta": b, "se": se}


def ivw(rs):
    rs = [r for r in rs if r is not None and np.isfinite(r["beta"]) and np.isfinite(r["se"]) and r["se"] > 0]
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    return {"beta": float((w * b).sum() / w.sum()), "se": float(w.sum() ** -0.5)}


def domcls(L):
    out = {}
    for sid, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude):
        P, Am, _ = split_fourier(f, a); _, _, i = classify(P, Am)
        out[int(sid)] = (Am[i], P[i]) if i >= 0 else (np.nan, np.nan)
    return out


# ---------------- samples
s = pd.read_parquet(b17); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["K0"] = A.MKs - 5 * np.log10(A.parallax / 100)
A["JK0"] = (A.J - A.K) - 1.5 * A.AK_TARG.clip(lower=0).fillna(0)
A["eplx"] = A.parallax / A.parallax_over_error
A = A.rename(columns={"parallax": "plx"})
A["FEXP"] = A.mh_xgboost
G = pd.read_parquet(gs)
G["K0"] = G.MKs - 5 * np.log10(G.parallax / 100)
G["JK0"] = (G.j_m - G.ks_m) - 1.5 * G.a_ks.clip(lower=0).fillna(0)
G = G.rename(columns={"parallax": "plx", "parallax_error": "eplx"})
N = pd.read_parquet(d19)
m = domcls(pd.read_parquet(c19))
N["a_dom"] = N.sid.map(lambda k: m.get(int(k), (np.nan, np.nan))[0])
N["p_dom"] = N.sid.map(lambda k: m.get(int(k), (np.nan, np.nan))[1])
a = pd.read_parquet(asp, columns=["gaia_dr3_source_id", "release", "snr", "j_mag", "k_mag", "plx", "e_plx"])
a = a[a.gaia_dr3_source_id.isin(N.sid)].sort_values(["release", "snr"], ascending=[False, False]).drop_duplicates("gaia_dr3_source_id")
N = N.merge(a, left_on="sid", right_on="gaia_dr3_source_id", how="left")
N["K0"] = N.MKs - 5 * np.log10(N.plx / 100)
N["JK0"] = (N.j_mag - N.k_mag) - 1.5 * (N.k_mag - N.K0).clip(lower=0)
N = N.rename(columns={"e_plx": "eplx"})
cols = ["MKs", "y", "FE", "a_dom", "p_dom", "K0", "JK0", "plx", "eplx"]
S = {"APOGEE_DR17": A[cols + ["FEXP"]].dropna(subset=cols[:4]).copy(),
     "GALAH_DR4": G[cols].dropna(subset=cols[:4]).copy(),
     "SDSSV_DR19_new_noflag": N[cols].dropna(subset=cols[:4]).copy()}
out = {"n": {k: len(v) for k, v in S.items()}}

# ---------------- R1 luminosity definition
R1 = {}
def addv(name, f):
    rs = {k: f(D) for k, D in S.items()}
    rs = {k: v for k, v in rs.items() if v is not None}
    rs["combined"] = ivw(list(rs.values())); R1[name] = rs
addv("(a) M_Ks bins", lambda D: fit(D))
for sl in [-0.4, -0.5, -0.62, -0.7, -0.8]:
    addv(f"(b) DeltaK bins, s={sl}", lambda D, sl=sl: fit(D.assign(DK=D.MKs - (-6.92 + sl * D.FE)), L="DK"))
def mbol(D):
    jk = D.JK0
    DD = D.assign(MB=D.MKs + 0.72 + 2.65 * jk - 0.67 * jk ** 2).dropna(subset=["MB"])
    DD = DD[(DD.JK0 > 0.6) & (DD.JK0 < 2.5)]  # BC_K calibration range; drops missing/bad 2MASS
    return fit(DD, L="MB")
addv("(c) M_bol bins (BC_K from J-K)", mbol)
def spline(D):
    B = patsy.dmatrix("cr(x, df=5) - 1", {"x": D.MKs.to_numpy()}, return_type="dataframe")
    DD = D.copy(); names = []
    for i, c in enumerate(B.columns[1:]):
        DD[f"s{i}"] = B[c].to_numpy(); names.append(f"s{i}")
    X, n, _ = design(DD, ["FE", *names])
    r = fit_logit(X, DD.y.to_numpy(float), n); b, se = r.coef("FE")
    return {"n": int(len(DD)), "beta": b, "se": se}
addv("(d) cubic spline in M_Ks", spline)
Ax = S["APOGEE_DR17"].dropna(subset=["FEXP"])
R1["(e) APOGEE, DeltaK from XP metallicity (s=-0.62)"] = fit(Ax.assign(DK=Ax.MKs - (-6.92 - 0.62 * Ax.FEXP)), L="DK")
R1["(e') same stars, M_Ks bins"] = fit(Ax)
ok = all(v["combined"]["beta"] / v["combined"]["se"] <= -2 for k, v in R1.items() if k[1] in "abcd") and \
     R1["(e) APOGEE, DeltaK from XP metallicity (s=-0.62)"]["beta"] / R1["(e) APOGEE, DeltaK from XP metallicity (s=-0.62)"]["se"] <= -2
sens = any(abs(v["combined"]["beta"] / v["combined"]["se"]) < 1 for k, v in R1.items() if k[1] in "abcd")
R1["verdict"] = "luminosity definition does not create the effect" if ok else ("luminosity-definition sensitive" if sens else "grey")
out["R1"] = R1

# ---------------- R2 Berkson null
cuts = [0.02, 0.03, 0.05]
nbins = [(0.005, 0.01), (0.01, 0.02), (0.02, 0.03), (0.03, 0.05), (0.05, 0.1)]
NREP = 300
obs = {}; null = {}
for k, D in S.items():
    D = D.copy(); D["lab"] = labs(D.MKs.to_numpy()); D["la"] = np.log10(D.a_dom.clip(1e-3))
    for c in cuts:
        obs.setdefault(f"<{c}", {})[k] = fit(D[D.a_dom < c])
    for lo, hi in nbins:
        sub = D[(D.a_dom >= lo) & (D.a_dom < hi)]
        obs.setdefault(f"[{lo},{hi})", {})[k] = fit(sub) if sub.y.nunique() == 2 and len(sub) > 60 else None
    pbin = D.groupby("lab").y.mean()
    Xb = pd.get_dummies(D.lab).to_numpy(float)
    Xr = np.column_stack([Xb, D.FE.to_numpy()])
    coef, res = {}, {}
    for g in (0, 1):
        mm = (D.y == g).to_numpy()
        cf, *_ = np.linalg.lstsq(Xr[mm], D.la.to_numpy()[mm], rcond=None)
        coef[g] = cf; res[g] = D.la.to_numpy()[mm] - Xr[mm] @ cf
    pb = D.lab.map(pbin).to_numpy()
    for rep in range(NREP):
        ys = (rng.random(len(D)) < pb).astype(float)
        la = np.where(ys == 1, Xr @ coef[1] + rng.choice(res[1], len(D)), Xr @ coef[0] + rng.choice(res[0], len(D)))
        Ds = D.assign(y=ys, a_dom=10 ** la)
        for c in cuts:
            null.setdefault(f"<{c}", {}).setdefault(k, []).append(fit(Ds[Ds.a_dom < c]))
        for lo, hi in nbins:
            sub = Ds[(Ds.a_dom >= lo) & (Ds.a_dom < hi)]
            if obs[f"[{lo},{hi})"][k] is not None:
                null.setdefault(f"[{lo},{hi})", {}).setdefault(k, []).append(fit(sub))
R2 = {}
for key in obs:
    ks = [k for k in S if obs[key].get(k) is not None]
    oc = ivw([obs[key][k] for k in ks])
    nc = np.array([ivw([null[key][k][i] for k in ks])["beta"] for i in range(NREP)])
    R2[key] = {"observed per survey": {k: obs[key][k] for k in ks}, "observed combined": oc,
               "null mean": float(nc.mean()), "null 2.5%": float(np.percentile(nc, 2.5)),
               "null 97.5%": float(np.percentile(nc, 97.5)),
               "observed minus null mean": float(oc["beta"] - nc.mean())}
below = all(R2[f"<{c}"]["observed combined"]["beta"] < R2[f"<{c}"]["null 2.5%"] for c in cuts)
large = any(R2[f"<{c}"]["null mean"] / R2[f"<{c}"]["observed combined"]["beta"] >= 0.5 for c in cuts)
R2["verdict"] = ("amplitude cuts do not create the effect" if below and not large else
                 "cuts can create a large part of it" if large else "grey")
# null for the uncut sample (sanity check: should be ~0)
out["R2"] = R2

# ---------------- R4 parallax dilution (APOGEE)
D = S["APOGEE_DR17"].copy(); D["poe"] = D.plx / D.eplx
b5 = fit(D[D.poe > 5]); b10 = fit(D[D.poe > 10]); b20 = fit(D[D.poe > 20])
hi = D[D.poe > 10]; tgt = D[(D.poe > 5) & (D.poe <= 10)].poe.to_numpy()
sims = []
for rep in range(200):
    pt = rng.choice(tgt, len(hi)); e2 = hi.plx.to_numpy() / pt
    add = np.sqrt(np.clip(e2 ** 2 - hi.eplx.to_numpy() ** 2, 0, None))
    p2 = hi.plx.to_numpy() + rng.normal(0, 1, len(hi)) * add
    with np.errstate(invalid="ignore", divide="ignore"):
        mk = hi.K0.to_numpy() + 5 * np.log10(p2 / 100)
    H = hi.assign(MKs=mk)[(p2 / e2 > 5) & (mk < -4.5) & np.isfinite(mk)]
    sims.append(fit(H)["beta"])
sims = np.array(sims); frac = (sims.mean() - b10["beta"]) / (b5["beta"] - b10["beta"])
R4 = {"poe>5": b5, "poe>10": b10, "poe>20": b20, "simulated poe>10 degraded to 5-10 noise: mean beta": float(sims.mean()),
      "sim sd": float(sims.std()), "fraction of the 10->5 change reproduced": float(frac),
      "verdict": "dilution explains the steepening" if frac >= 0.7 else ("selection, not dilution" if frac < 0.3 else "grey")}
for c in (5, 10, 20):
    sub = D[(D.poe > c) & (D.plx > 0.5)]
    R4[f"poe>{c}, d<2 kpc"] = fit(sub)
out["R4"] = R4

# ---------------- R5 SIMEX
R5 = {}
for sig in (0.05, 0.10):
    per = {}
    for k, D in S.items():
        lam = [0, 0.5, 1, 1.5, 2]; bs = []
        for l in lam:
            if l == 0:
                bs.append(fit(D)["beta"]); continue
            bs.append(np.mean([fit(D.assign(FE=D.FE + rng.normal(0, np.sqrt(l) * sig, len(D))))["beta"] for _ in range(30)]))
        c = np.polyfit(lam, bs, 2)
        per[k] = {"naive": bs[0], "simex": float(np.polyval(c, -1))}
    R5[f"sigma={sig}"] = per
out["R5"] = R5

# ---------------- R6 spurious periods (exploratory)
bad = [365.25, 182.6, 121.7] + [62.97 * i for i in range(1, 7)]
R6 = {}
for k, D in S.items():
    keep = np.ones(len(D), bool)
    for p in bad:
        keep &= ~(np.abs(D.p_dom / p - 1) < 0.03).to_numpy()
    R6[k] = {"removed": int((~keep).sum()), **fit(D[keep])}
R6["combined"] = ivw([R6[k] for k in S])
out["R6"] = R6

Path(outp).write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))
