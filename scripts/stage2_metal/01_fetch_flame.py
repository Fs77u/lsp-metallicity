"""Stage 2 (metallicity effect), step 1: FLAME mass/age for the stage-1 sample.

Two FLAME flavours from Gaia DR4:
  ap_xp  : mass_flame, age_flame, evolstage_flame, lum_flame (GSP-Phot input)
  ap_rvs : mass_flame_spec, age_flame_spec (GSP-Spec input)
Same volume-limited LPV selection as scripts/01_fetch_dr4_lpv.py.
Output: data/flame.parquet
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.source_id,
       xp.mass_flame, xp.mass_flame_lower, xp.mass_flame_upper,
       xp.age_flame, xp.age_flame_lower, xp.age_flame_upper,
       xp.evolstage_flame, xp.lum_flame, xp.flags_flame,
       rvs.mass_flame_spec, rvs.age_flame_spec, rvs.flags_flame_spec
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr4.ap_xp AS xp ON xp.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr4.ap_rvs AS rvs ON rvs.source_id = lpv.source_id
WHERE lpv.score_lpv >= 3 AND gs.parallax > 0.3333 AND gs.parallax_over_error > 5
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""
SID_MAX = 6_917_528_997_577_384_320


def fetch(lo, hi, depth=0):
    try:
        return [run(ADQL.format(lo=lo, hi=hi)).to_pandas()]
    except RuntimeError:
        if depth >= 6:
            raise
        mid = (lo + hi) // 2
        return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)


def main():
    n = 32
    edges = [SID_MAX * i // n for i in range(n)] + [SID_MAX + 1]
    parts = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        parts += fetch(lo, hi)
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df.to_parquet(ROOT / "data" / "flame.parquet")
    print(f"{len(df)} rows")


if __name__ == "__main__":
    main()
