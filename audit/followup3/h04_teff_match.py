"""Exploratory (not pre-registered): follow-up test 3a matching (Teff +-50 K & M_Ks +-0.15; J-Ks raw +-0.03 & M_Ks) on
the GALAH sample written by h03. Usage: python h04_teff_match.py H03_sample.parquet OUT.json"""
import json, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
d = pd.read_parquet(sys.argv[1]); d["JK"] = d.j_m - d.ks_m
L, C = d[d.y == 1], d[d.y == 0]; rng = np.random.default_rng(1); res = {}
for name, cols, tol in [("M_Ks only", ["MKs"], [0.15]), ("Teff + M_Ks", ["teff", "MKs"], [50, 0.15]), ("J-Ks raw + M_Ks", ["JK", "MKs"], [0.03, 0.15])]:
    t = cKDTree(C[cols].to_numpy(float) / tol)
    ll = t.query_ball_point(L[cols].to_numpy(float) / tol, r=1 - 1e-12, p=np.inf)
    v = np.array([L.FE.iloc[i] - C.FE.to_numpy()[c].mean() for i, c in enumerate(ll) if len(c)])
    b = [v[rng.integers(0, len(v), len(v))].mean() for _ in range(2000)]
    res[name] = {"D": float(v.mean()), "se": float(np.std(b, ddof=1)), "n_lsp_matched": int(len(v))}
json.dump(res, open(sys.argv[2], "w"), indent=1); print(json.dumps(res, indent=1))
