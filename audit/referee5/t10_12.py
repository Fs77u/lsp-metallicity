"""T10-T12 (pre-registered, PREREGISTRATION.md addendum 3, commit c39c788). Usage: python t10_12.py APOGEE_FROM_PROJECT.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402

out = {}
# T10
def meta(b, s):
    b, s = np.array(b), np.array(s); w = 1 / s**2; k = len(b)
    m = (w * b).sum() / w.sum(); se = 1 / np.sqrt(w.sum()); Q = (w * (b - m)**2).sum()
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w**2).sum() / w.sum()))
    ws = 1 / (s**2 + tau2); mr = (ws * b).sum() / ws.sum(); ser = 1 / np.sqrt(ws.sum())
    hk = np.sqrt((ws * (b - mr)**2).sum() / ((k - 1) * ws.sum())); hk = max(hk, ser)
    tq = stats.t.ppf(0.975, k - 1); tp = stats.t.ppf(0.975, k - 2)
    pi = np.sqrt(tau2 + ser**2) * tp
    return {"common": [float(m), float(se)], "Q": float(Q), "p_Q": float(stats.chi2.sf(Q, k - 1)), "I2": float(I2), "tau2": float(tau2),
            "tau": float(np.sqrt(tau2)), "random DL": [float(mr), float(ser)], "random 95% CI (normal)": [float(mr - 1.96 * ser), float(mr + 1.96 * ser)],
            "HK SE": float(hk), "random 95% CI (HK, t_{k-1})": [float(mr - tq * hk), float(mr + tq * hk)],
            "95% prediction interval (t_{k-2})": [float(mr - pi), float(mr + pi)]}
out["T10 flag-free, de-duplicated (APOGEE w/o GALAH, GALAH, DR19 w/o GALAH)"] = meta([-0.3196, -0.2727, -0.5337], [0.1176, 0.1018, 0.1059])
out["T10 pre-registered (APOGEE, GALAH, DR19 prereg)"] = meta([-0.359, -0.2727, -0.82], [0.115, 0.1018, 0.13])

s = pd.read_parquet(sys.argv[1]); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["r"] = A.a_dom / (1e-7 * A.p_dom ** 2.5)
out["n"] = int(len(A)); out["check beta"] = beta(A)
# T11
inlsp = (A.a_dom < 0.35) & (A.r < 1)
out["T11 consistency: LSP_dom == (a_dom<0.35 & r<1)"] = float((inlsp.astype(float) == A.y).mean())
t11 = {}
for f in (0.5, 0.7):
    t11[f"(a) f={f}"] = beta(A.assign(y=((A.a_dom < 0.35 * 1) & (A.r < f)).astype(float)))
non = A[A.y == 0]
for lab, lo, hi in [("r<0.25", 0, 0.25), ("0.25-0.5", 0.25, 0.5), ("0.5-1", 0.5, 1)]:
    g = A[(A.y == 1) & (A.r >= lo) & (A.r < hi)]
    t11[f"(b) LSP {lab} vs all non-LSP"] = beta(pd.concat([g, non]))
    t11[f"(b) LSP {lab} median FE, n"] = [float(g.FE.median()), int(len(g))]
t11["(b) non-LSP median FE"] = float(non.FE.median())
L = A[A.y == 1].assign(lr=lambda d: np.log10(d.r))
lab = np.unique(np.digitize(L.MKs, np.arange(-9, -4.49, 0.25)), return_inverse=True)[1]
X, names, _ = design(L, ["FE"], bins=lab)
Xa = np.asarray(X, float); coef, *_ = np.linalg.lstsq(Xa, L.lr.to_numpy(), rcond=None)
res = L.lr.to_numpy() - Xa @ coef; cov = np.linalg.inv(Xa.T @ Xa) * res.var(ddof=Xa.shape[1])
k = names.index("FE"); t11["(c) dlog10 r/d[Fe/H] among LSP stars, fixed M_Ks"] = [float(coef[k]), float(np.sqrt(cov[k, k]))]
comp = []
for fr, am, ad in zip(A.model_phot_frequency, A.model_g_amplitude, A.a_dom):
    P, Am = split_fourier(fr, am)[:2]; P = np.asarray(P, float); Am = np.asarray(Am, float)
    ok = np.isfinite(P) & np.isfinite(Am) & (P > 0)
    nl = ok & ~((Am < 0.35) & (Am < 1e-7 * P ** 2.5))
    comp.append(bool((Am[nl] > 0.5 * ad).any()) if nl.any() else False)
A["comp"] = comp
for lab_, lo, hi in [("r<0.25", 0, 0.25), ("0.25-0.5", 0.25, 0.5), ("0.5-1", 0.5, 1)]:
    g = A[(A.y == 1) & (A.r >= lo) & (A.r < hi)]
    t11[f"(d) competing pulsation fraction {lab_}"] = float(g.comp.mean())
Ly = A[A.y == 1]
t11["(d) P(competing) vs FE among LSP stars (logit, fixed M_Ks)"] = beta(Ly.assign(y=Ly.comp.astype(float)))
out["T11"] = t11
# T12
def beta_bins(d, edges, xcol="MKs", col="FE"):
    lab = np.unique(np.digitize(d[xcol], edges), return_inverse=True)[1]
    X, n, _ = design(d.assign(FE=d[col]), ["FE"], bins=lab); r = fit_logit(X, d.y.astype(float).to_numpy(), n)
    b, se = r.coef("FE"); return [float(b), float(se)]
t12 = {}
for w in (0.15, 0.25, 0.5):
    t12[f"(a) M_Ks bin {w}"] = beta_bins(A, np.arange(-9, -4.49, w))
t12["(a) M_Ks bin 0.25 shifted 0.125"] = beta_bins(A, np.arange(-9.125, -4.3, 0.25))
for sl in (0, -0.3, -0.62, -0.9):
    dk = A.MKs - (-6.92 + sl * A.FE)
    t12[f"(b) DeltaK slope {sl}"] = beta_bins(A.assign(DK=dk), np.arange(dk.min() - 0.01, dk.max() + 0.25, 0.25), xcol="DK")
rng = np.random.default_rng(5)
base = beta_bins(A, np.arange(-9, -4.49, 0.25))
dk0 = A.MKs - (-6.92 - 0.62 * A.FE); based = beta_bins(A.assign(DK=dk0), np.arange(dk0.min() - 0.01, dk0.max() + 0.25, 0.25), xcol="DK")
for sg in (0.05, 0.10):
    r1, r2 = [], []
    for _ in range(200):
        fn = A.FE + rng.normal(0, sg, len(A))
        r1.append(beta_bins(A.assign(FN=fn), np.arange(-9, -4.49, 0.25), col="FN")[0])
        dk = A.MKs - (-6.92 - 0.62 * fn)
        r2.append(beta_bins(A.assign(FN=fn, DK=dk), np.arange(dk.min() - 0.01, dk.max() + 0.25, 0.25), xcol="DK", col="FN")[0])
    t12[f"(c) sigma={sg}: covariate only (M_Ks bins) mean beta, ratio"] = [float(np.mean(r1)), float(np.mean(r1) / base[0])]
    t12[f"(c) sigma={sg}: covariate and DeltaK mean beta, ratio"] = [float(np.mean(r2)), float(np.mean(r2) / based[0])]
out["T12"] = t12
json.dump(out, open(sys.argv[2], "w"), indent=1); print(json.dumps(out, indent=1))
