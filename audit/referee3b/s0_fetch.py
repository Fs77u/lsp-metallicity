"""Fetch DR4 chemical_type (GALAH, DR19 samples) and XGBoost [M/H] for globular-cluster members.
Usage: python s0_fetch.py GALAH_H03 DR19_NEW GC_MEMBERS OUTDIR"""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from lspml.tap import run  # noqa: E402
g, n, gc, out = sys.argv[1:5]
out = Path(out)
ids = sorted(set(pd.read_parquet(g).source_id.astype("int64")) | set(pd.read_parquet(n).sid.astype("int64")))
parts = []
for i in range(0, len(ids), 800):
    q = "SELECT source_id, chemical_type, score_lpv FROM gaiadr4.vari_long_period_variable WHERE source_id IN (%s)" % ",".join(map(str, ids[i:i + 800]))
    parts.append(run(q, sync=True).to_pandas())
pd.concat(parts).to_parquet(out / "chemtype.parquet")
m = pd.read_csv(gc)
ids = sorted(set(m.source_id.astype("int64")))
parts = []
for i in range(0, len(ids), 800):
    q = "SELECT source_id, mh_xgboost, teff_xgboost FROM external.xgboost_table1 WHERE source_id IN (%s)" % ",".join(map(str, ids[i:i + 800]))
    parts.append(run(q, sync=True).to_pandas())
pd.concat(parts).to_parquet(out / "gc_xgb.parquet")
print("done")
