"""Exploratory (not pre-registered), prompted by test 3b: AK_TARG (RJCE, H-[4.5]) vs 3-D-map extinction in M_Ks.
Usage: python f04_extinction_check.py FRESH_TABLE STAGE3_STARS OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
s = pd.read_parquet(sys.argv[1]); s = s[s.score_lpv >= 3]
w = pd.read_parquet(sys.argv[2], columns=["source_id", "A0_map"])
s = s.merge(w, on="source_id", how="left")
out = {}
def fit(d, lab=""):
    l = np.unique(np.digitize(d.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(d, ["FE_H"], bins=l); r = fit_logit(X, d.y.to_numpy(float), n)
    return {"n": int(len(d)), "beta": r.coef("FE_H")[0], "se": r.coef("FE_H")[1]}
d = base_cuts(s); out["paper (AK_TARG)"] = fit(d)
s2 = s.copy(); s2["AK_TARG"] = 0.078 * s2.A0_map
out["A_K = 0.078 A0_map"] = fit(base_cuts(s2))
d["AKmap"] = 0.078 * d.A0_map
for lo, hi in [(3200, 3500), (3500, 3700), (3700, 3900), (3900, 4500)]:
    q = d[(d.TEFF >= lo) & (d.TEFF < hi)]
    out[f"median AK_TARG - AK_map, Teff {lo}-{hi}"] = float((q.AK_TARG - q.AKmap).median())
out["corr(AK_TARG - AK_map, FE_H)"] = float(np.corrcoef(d.AK_TARG - d.AKmap, d.FE_H)[0, 1])
out["median AK_TARG - AK_map, LSP / non-LSP"] = [float((d.AK_TARG - d.AKmap)[d.y == 1].median()), float((d.AK_TARG - d.AKmap)[d.y == 0].median())]
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
