"""Exploratory (not pre-registered): (1) what distinguishes APOGEE stars without an XP metallicity; (2) Table 1 rows with
mean-centred amplitude correction plus a step offset. Usage: python s_explore.py DR17_FRESH OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
def labs(x, w=0.25):
    e = np.arange(np.nanmin(x) - 1e-6, np.nanmax(x) + w, w); return np.unique(np.digitize(x, e), return_inverse=True)[1]
def fit(dd, fe="FE"):
    X, n, _ = design(dd, [fe], bins=labs(dd.MKs.to_numpy(float))); r = fit_logit(X, dd.y.to_numpy(float), n); b, se = r.coef(fe)
    return {"n": len(dd), "beta": b, "se": se}
s = pd.read_parquet(sys.argv[1]); A = base_cuts(s[s.score_lpv >= 3]).rename(columns={"FE_H": "FE"})
A["noxp"] = A.mh_xgboost.isna()
o = {}
o["share without XP by telescope"] = A.groupby("TELESCOPE").noxp.agg(["mean", "size"]).to_dict()
o["share without XP by |b|<5"] = A.groupby(A.GLAT.abs() < 5).noxp.agg(["mean", "size"]).to_dict()
o["median ruwe with/without"] = [float(A.ruwe[~A.noxp].median()), float(A.ruwe[A.noxp].median())]
o["median NVISITS with/without"] = [float(A.NVISITS[~A.noxp].median()), float(A.NVISITS[A.noxp].median())]
o["median |b| with/without"] = [float(A.GLAT[~A.noxp].abs().median()), float(A.GLAT[A.noxp].abs().median())]
o["median G with/without"] = [float(A.phot_g_mean_mag[~A.noxp].median()), float(A.phot_g_mean_mag[A.noxp].median())]
o["frac G<10 with/without"] = [float((A.phot_g_mean_mag[~A.noxp] < 10).mean()), float((A.phot_g_mean_mag[A.noxp] < 10).mean())]
o["mean FE LSP-nonLSP, without XP"] = float(A[A.noxp & (A.y == 1)].FE.mean() - A[A.noxp & (A.y == 0)].FE.mean())
o["mean FE LSP-nonLSP, with XP"] = float(A[~A.noxp & (A.y == 1)].FE.mean() - A[~A.noxp & (A.y == 0)].FE.mean())
# chance probability: random subsets of 183 stars from the full sample
rng = np.random.default_rng(1); bs = []
for _ in range(500):
    idx = rng.choice(len(A), A.noxp.sum(), replace=False)
    try:
        bs.append(fit(A.iloc[idx])["beta"])
    except Exception:
        pass
bs = np.array(bs); bs = bs[np.isfinite(bs)]
o["random 183-star subsets: frac beta >= +0.906"] = float((bs >= 0.906).mean()); o["random subsets sd"] = float(bs.std())
# Table 1 with mean-centring
p = A.copy(); p["lA"] = np.where(p.y == 1, np.log10(p.amp_lsp), np.log10(p.a_dom)); p = p[np.isfinite(p.lA)].copy(); L = p.y.to_numpy() == 1
def slope(d):
    X = np.column_stack([np.ones(len(d)), d.lA, d.MKs]); b, *_ = np.linalg.lstsq(X, d.FE, rcond=None); return b[1]
sL, sN = slope(p[L]), slope(p[~L])
for D0 in (0.0, 0.02, 0.04):
    for mode in ("none", "median", "mean"):
        fe = p.FE.copy()
        if mode != "none":
            cL = p.lA[L].median() if mode == "median" else p.lA[L].mean(); cN = p.lA[~L].median() if mode == "median" else p.lA[~L].mean()
            fe[L] = p.FE[L] - sL * (p.lA[L] - cL); fe[~L] = p.FE[~L] - sN * (p.lA[~L] - cN)
        o[f"Table1 D0={D0} centring={mode}"] = fit(p.assign(f2=fe + D0 * p.y), fe="f2")
json.dump(o, open(sys.argv[2], "w"), indent=1, default=float); print(json.dumps(o, indent=1, default=float))
