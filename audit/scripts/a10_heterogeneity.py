"""Audit: is the APOGEE slope homogeneous across Teff, luminosity, sky and telescope? (exploratory)
Usage: python a10_heterogeneity.py STAR_TABLE OUT_PREFIX"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
s = pd.read_parquet(sys.argv[1]); d = base_cuts(s)
E = np.arange(-9.0, -4.5 + 1e-9, 0.25)
lab = np.unique(np.digitize(d.MKs, E), return_inverse=True)[1]
out = {}
def inter(name, g):
    dd = d.assign(g=g.astype(float), gx=g.astype(float) * d.FE_H)
    X, n, _ = design(dd, ["FE_H", "g", "gx"], bins=lab)
    r = fit_logit(X, dd.y.to_numpy(), n)
    out[name] = {"beta_ref": r.coef("FE_H"), "interaction": r.coef("gx")}
inter("Teff<3500 vs >=3500", d.TEFF < 3500)
inter("LCO (south) vs APO", d.TELESCOPE == "lco25m")
inter("|b|<10 vs >10", d.b.abs() < 10)
inter("M_Ks<-6.5 vs fainter", d.MKs < -6.5)
rows = []
for lo, hi in [(3200, 3500), (3500, 3700), (3700, 3900), (3900, 4100), (4100, 4500)]:
    dd = d[d.TEFF.between(lo, hi, inclusive="left")]
    l2 = np.unique(np.digitize(dd.MKs, np.arange(-9, -4.5 + 1e-9, 0.5)), return_inverse=True)[1]
    X, n, _ = design(dd, ["FE_H"], bins=l2)
    r = fit_logit(X, dd.y.to_numpy(), n)
    rows.append({"Teff": f"{lo}-{hi}", "n": len(dd), "frac_lsp": dd.y.mean(), "beta": r.coef("FE_H")[0], "se": r.coef("FE_H")[1],
                 "median_FeH": dd.FE_H.median(), "median_MKs": dd.MKs.median()})
out["by_Teff"] = rows
json.dump(out, open(f"{sys.argv[2]}_heterogeneity.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
