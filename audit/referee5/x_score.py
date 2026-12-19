"""EXPLORATORY: beta by score_lpv in GALAH and DR19 new (no flags). Usage: python x_score.py H03 DR19_NOFLAG LPV_CACHE OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from t_common import beta  # noqa: E402
G = pd.read_parquet(sys.argv[1]); N = pd.read_parquet(sys.argv[2]); L = pd.read_parquet(sys.argv[3])
N = N.merge(L[["source_id", "score_lpv"]], left_on="sid", right_on="source_id", how="left")
out = {}
for k, D in [("GALAH", G), ("DR19_noflag", N)]:
    out[k] = {f"score={sc}": beta(D[D.score_lpv == sc]) for sc in (3, 4)}
Path(sys.argv[4]).write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
