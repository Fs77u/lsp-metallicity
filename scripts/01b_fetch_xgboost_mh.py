"""Step 1b: verification metallicities for the step-1 sample.

APOGEE (VizieR III/286) could not be reached from the analysis environment on
2026-12-14, so the check uses the APOGEE-trained XGBoost [M/H] from Gaia XP
spectra (Andrae, Rix & Chandra 2023, ApJS 267, 8), served by the Gaia archive
as external.xgboost_table1. Its source_id is the DR3 one, which equals the DR4
one for the large majority of bright stars; unmatched stars are just dropped.
`in_training_sample` = 1 marks stars that are themselves in APOGEE DR17.

Usage:  python scripts/01b_fetch_xgboost_mh.py
Output: data/xgboost_mh.parquet
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT x.source_id, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost, x.in_training_sample
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
JOIN external.xgboost_table1 AS x ON x.source_id = lpv.source_id
WHERE lpv.score_lpv >= 3 AND gs.parallax > 0.3333 AND gs.parallax_over_error > 5
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""
SID_MAX = 6_917_528_997_577_384_320


CACHE = ROOT / "data" / "chunks_xgb"


def fetch(lo, hi, depth=0):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{lo}_{hi}.parquet"
    if f.exists():
        return [pd.read_parquet(f)]
    try:
        d = run(ADQL.format(lo=lo, hi=hi)).to_pandas()
        d.to_parquet(f)
        return [d]
    except RuntimeError:
        if depth >= 6:
            raise
        mid = (lo + hi) // 2
        return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)


def main():
    n = 16
    edges = [SID_MAX * i // n for i in range(n)] + [SID_MAX + 1]
    parts = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        parts += fetch(lo, hi)
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df.to_parquet(ROOT / "data" / "xgboost_mh.parquet")
    print(f"{len(df)} rows")


if __name__ == "__main__":
    main()
