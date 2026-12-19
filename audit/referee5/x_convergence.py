"""EXPLORATORY (re-review request): diagnose converged=False of the IRLS fits and refit with a second optimiser.
For GALAH, DR19 flag-free and DR19 pre-registered (flags applied), main fit and Teff>3500 fit:
(1) bins with all-LSP or no-LSP stars (quasi-separated intercepts); (2) audit IRLS with maxiter 2000;
(3) statsmodels Logit (Newton, then BFGS) with the same design; (4) audit IRLS after dropping separated bins.
Usage: python x_convergence.py H03_SAMPLE DR19_NOFLAG_WITH_ASPCAP OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import EDGES  # noqa: E402
from auditlib.logit import fit_logit, design  # noqa: E402
gs, d19, outp = sys.argv[1:4]
G = pd.read_parquet(gs).rename(columns={"teff": "TEFF"})
N = pd.read_parquet(d19); N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
S = {"GALAH": G, "DR19_noflag": N, "DR19_prereg": N[~N.flagged]}
out = {}
for nm, D0 in S.items():
    for cut, D in [("all", D0), ("Teff>3500", D0[D0.TEFF > 3500])]:
        D = D.dropna(subset=["MKs", "y", "FE"])
        lab = np.unique(np.digitize(D.MKs, EDGES), return_inverse=True)[1]
        X, names, _ = design(D, ["FE"], bins=lab); X = np.asarray(X, float); y = D.y.astype(float).to_numpy()
        k = names.index("FE")
        g = pd.DataFrame({"b": lab, "y": y}).groupby("b").y.agg(["size", "mean"])
        sep = g[(g["mean"] == 0) | (g["mean"] == 1)]
        r0 = fit_logit(X, y, names); r1 = fit_logit(X, y, names, maxiter=2000)
        res = {"n": int(len(D)), "separated bins (n stars)": [int(s) for s in sep["size"]],
               "IRLS 200": [float(r0.beta[k]), float(np.sqrt(r0.cov[k, k])), bool(r0.converged)],
               "IRLS 2000": [float(r1.beta[k]), float(np.sqrt(r1.cov[k, k])), bool(r1.converged)]}
        for meth in ("newton", "bfgs"):
            try:
                m = sm.Logit(y, X).fit(method=meth, maxiter=5000, disp=0)
                res[f"statsmodels {meth}"] = [float(m.params[k]), float(m.bse[k]), bool(m.mle_retvals.get("converged", False))]
            except Exception as e:  # noqa: BLE001
                res[f"statsmodels {meth}"] = str(e)[:120]
        keep = ~np.isin(lab, sep.index.to_numpy())
        if keep.sum() < len(D):
            D2 = D[keep]; lab2 = np.unique(lab[keep], return_inverse=True)[1]
            X2, n2, _ = design(D2, ["FE"], bins=lab2); r2 = fit_logit(np.asarray(X2, float), D2.y.astype(float).to_numpy(), n2)
            res["IRLS without separated bins"] = [float(r2.beta[n2.index("FE")]), float(np.sqrt(r2.cov[n2.index("FE"), n2.index("FE")])), bool(r2.converged), int(keep.sum())]
        out[f"{nm} {cut}"] = res
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
