"""Missing giants, step 1c: all-sky [M/H] >= 0.4 giants (the top metallicity bin), see preregistration addendum.

1) source_ids from external.xgboost_table1 alone (fast): logg < 3.8, mh >= 0.4, catwise_w1 < 12.5, in 16 source_id ranges.
2) the same Gaia DR3 columns as 01_fetch.py via TAP uploads of those ids (same parallax/colour/M_G cuts).
Output: data/metalrich_allsky.parquet
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lspml.tap import run  # noqa: E402

D = ROOT / "missing_giants" / "data"
CACHE = D / "chunks_mr"
SID_MAX = 6_917_528_997_577_384_320
QID = """SELECT source_id, catwise_w1 FROM external.xgboost_table1
WHERE source_id >= {lo} AND source_id < {hi} AND logg_xgboost < 3.8 AND mh_xgboost >= 0.4 AND catwise_w1 < 12.5"""
QUP = """SELECT g.source_id, g.l, g.b, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag,
 g.phot_rp_mean_mag, g.phot_g_mean_flux_over_error, g.phot_g_n_obs, g.phot_rp_mean_flux_over_error, g.phot_rp_n_obs,
 g.ruwe, g.phot_variable_flag, g.non_single_star, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost, x.catwise_w1
FROM tap_upload.ids AS u JOIN external.xgboost_table1 AS x ON x.source_id=u.sid
JOIN gaiadr3.gaia_source AS g ON g.source_id=x.source_id
WHERE g.parallax > 0.25 AND g.parallax_over_error > 5 AND g.bp_rp > 1.0
 AND g.parallax < 100*POWER(10.0,(4-g.phot_g_mean_mag)/5.0)"""


def main():
    import importlib
    up = importlib.import_module("01b_fetch_clusters")
    up.Q = QUP
    up.CACHE = CACHE
    CACHE.mkdir(parents=True, exist_ok=True)
    idf = D / "metalrich_ids.parquet"
    if not idf.exists():
        def get(lo, hi):
            p = run(QID.format(lo=lo, hi=hi), sync=True).to_pandas()
            if len(p) >= 50000:  # sync row cap: split
                mid = (lo + hi) // 2
                return pd.concat([get(lo, mid), get(mid, hi)], ignore_index=True)
            return p
        n = 32
        edges = [SID_MAX * k // n for k in range(n)] + [SID_MAX + 1]
        with ThreadPoolExecutor(4) as ex:
            parts = list(ex.map(lambda k: get(edges[k], edges[k + 1]), range(n)))
        ids = pd.concat(parts, ignore_index=True)
        ids.columns = [c.lower() for c in ids.columns]
        ids.to_parquet(idf)
    ids = np.unique(pd.read_parquet(idf).source_id.astype(np.int64))
    chunks = np.array_split(ids, len(ids) // 2500 + 1)
    print(len(ids), "ids in", len(chunks), "uploads", flush=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda ic: up.job(*ic), enumerate(chunks)))
    df = pd.concat([pd.read_parquet(f) for f in CACHE.glob("*.parquet")], ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df.drop_duplicates("source_id").to_parquet(D / "metalrich_allsky.parquet")
    print("rows", len(df))


if __name__ == "__main__":
    main()
