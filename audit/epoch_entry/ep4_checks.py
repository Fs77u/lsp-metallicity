"""Convergence check (merged luminosity bins) and amplitude description for EP. Usage: python ep4_checks.py TABLE.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
d = pd.read_parquet(sys.argv[1]); d["mag"] = d.gmag.astype(float); out = {}
def b(dd, y, minc=30):
    lab = lum_bins(dd.MKs.to_numpy(float), 0.25, -9.0, None, minc)
    X, n, _ = design(dd, ["FE", "mag", "logn"], bins=lab); r = fit_logit(X, dd[y].to_numpy(float), n); be, se = r.coef("FE")
    return {"n": int(len(dd)), "beta": be, "se": se, "converged": bool(r.converged)}
nm = d.score_lpv.isna()
for name, dd in [("E1 all", d), ("E2 non-members", d[nm])]:
    out[name + " merged bins"] = b(dd, "y")
out["E3 any merged bins"] = b(d, "y_any")
A = d[["A1", "A2", "A3"]].max(axis=1)
out["median dominant semi-amplitude of own LSP-dom stars: members / non-members"] = [float(A[(d.y == 1) & ~nm].median()), float(A[(d.y == 1) & nm].median())]
for lo in (0.005, 0.01):
    dd = d.assign(y2=((d.y == 1) & (A >= lo)).astype(float))
    out[f"E1 with LSP-dom requiring amplitude >= {lo} mag"] = b(dd, "y2") | {"n_pos": int(dd.y2.sum())}
    out[f"E2 non-members, amplitude >= {lo}"] = b(dd[nm], "y2") | {"n_pos": int(dd.y2[nm].sum())}
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
