"""EXPLORATORY (not pre-registered): circular = e/sigma_e < 2.5 instead of e < 0.05.
The catalogue sigma_e (~0.05-0.07 at short P) makes 'e < 0.05' reject most noisy circular
orbits; a significance cut follows the Rayleigh core seen in fig_circularization.png."""
import json
from pathlib import Path
import numpy as np, pandas as pd
import circ
ROOT = Path(__file__).resolve().parents[1]
df = pd.read_parquet(ROOT / "data" / "orbits.parquet")
b = circ.base_sample(df)
b = b[b.eccentricity_error > 0]
out = {}
for s in ("gspspec", "xgboost"):
    d = circ.with_system(b, s, relaxed=(s == "gspspec"))
    d["circ"] = ((d.eccentricity / d.eccentricity_error) < 2.5).astype(float)
    th, bt = circ.bootstrap(d, nboot=50)
    out[s] = dict(n=len(d), gamma=float(th[3]), sigma=float(np.std(bt[:, 3])),
                  theta=dict(zip(circ.NAMES, map(float, th))))
    print(s, out[s], flush=True)
(ROOT / "results" / "explore_significance.json").write_text(json.dumps(out, indent=1))
