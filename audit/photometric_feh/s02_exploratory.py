"""Exploratory checks (NOT pre-registered; written after seeing the P1 result) for the SkyMapper test.
Usage: python s02_exploratory.py SAMPLE.parquet STAGE4_APOGEE.parquet SMSS_TSV[,..] OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402

rng = np.random.default_rng(7)
d = pd.read_parquet(sys.argv[1]); a = pd.read_parquet(sys.argv[2]); out = {}
EDGES = np.arange(-9.0, -3.0 + 1e-9, 0.25)


def rd(f):
    t = pd.read_csv(f, sep="\t", comment="#", skiprows=[1, 2], dtype=str)
    t = t[t.Gaia.fillna("").str.strip().str.isdigit()].copy(); t["sid"] = t.Gaia.astype("int64")
    t["FE_SM"] = pd.to_numeric(t["[Fe/H]"], errors="coerce")
    return t[["sid", "FE_SM"]]


def fit(dd, covs=("FE",), key="FE"):
    lab = np.unique(np.digitize(dd.MKs, EDGES), return_inverse=True)[1]
    X, n, _ = design(dd, list(covs), bins=lab)
    r = fit_logit(X, dd.y.to_numpy(float), n)
    b, se = r.coef(key)
    return {"n": int(len(dd)), "n_lsp": int(dd.y.sum()), "beta": b, "se": se, "z": b / se}


out["E2 FE quantiles"] = {str(k): v for k, v in d.FE.quantile([.05, .25, .5, .75, .95]).round(2).items()}
out["E3 FE>-1"] = fit(d[d.FE > -1]); out["E3 FE<=-1"] = fit(d[d.FE <= -1])
out["E3 LSP rate by FE tercile"] = {str(k): float(v) for k, v in d.groupby(pd.qcut(d.FE, 3), observed=True).y.mean().round(3).items()}
# E1: SkyMapper vs APOGEE for DR4 LPVs (any Teff, any luminosity)
sm = pd.concat([rd(f) for f in sys.argv[3].split(",")]).drop_duplicates("sid")
m = a.merge(sm, left_on="source_id", right_on="sid")
m = m[(m.FE_H_FLAG == 0) & np.isfinite(m.FE_H) & ~m.ell.astype(bool)]
dl = m.FE_SM - m.FE_H
lam_ap = np.cov(m.FE_SM, m.FE_H)[0, 1] / m.FE_SM.var()
bl = []
for _ in range(2000):
    i = rng.integers(0, len(m), len(m)); mm = m.iloc[i]
    bl.append(np.cov(mm.FE_SM, mm.FE_H)[0, 1] / mm.FE_SM.var())
out["E1 SMSS vs APOGEE (LPVs)"] = {"n": int(len(m)), "n_lsp": int(m.lsp_dom.sum()), "corr": float(np.corrcoef(m.FE_SM, m.FE_H)[0, 1]),
                                   "mean_SM_minus_AP": float(dl.mean()), "std": float(dl.std()),
                                   "LSP_mean_diff": float(dl[m.lsp_dom.astype(bool)].mean()), "nonLSP_mean_diff": float(dl[~m.lsp_dom.astype(bool)].mean()),
                                   "attenuation_lambda=cov(SM,AP)/var(SM)": float(lam_ap), "lambda_se": float(np.std(bl, ddof=1))}
# E4: attenuation with XP as the independent reference on the main sample
x = d[np.isfinite(d.mh_xgboost)]
lam_xp = np.cov(x.FE, x.mh_xgboost)[0, 1] / x.FE.var()
out["E4 attenuation vs XP (main sample)"] = {"lambda": float(lam_xp), "std_SM": float(x.FE.std()), "std_XP": float(x.mh_xgboost.std())}
# expected observed beta if the true effect were the APOGEE one, given dilution (logistic ~ linear in this regime)
for k, lam in [("APOGEE", lam_ap), ("XP", lam_xp)]:
    e = -0.36 * lam; obs = out_p1 = None
out["E5 expected beta under H1 (-0.36 x lambda)"] = {"via APOGEE lambda": float(-0.36 * lam_ap), "via XP lambda": float(-0.36 * lam_xp)}
# E6: does |SM - XP| grow with variability amplitude (noise from non-simultaneous u/v vs BP)?
x = x.assign(adel=np.abs(x.FE - x.mh_xgboost - (x.FE - x.mh_xgboost).median()))
out["E6 median |SM-XP| by amplitude tercile"] = {str(k): float(v) for k, v in x.groupby(pd.qcut(x.la, 3), observed=True).adel.median().round(3).items()}
out["E6 by LSP flag"] = {str(k): float(v) for k, v in x.groupby("y").adel.median().round(3).items()}
json.dump(out, open(sys.argv[4], "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
