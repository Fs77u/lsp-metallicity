"""Stage 3, step 3: a coarse 3D extinction map built from Gaia itself.

Published 3D dust maps (Bayestar, Edenhofer+2023, Marshall+2006) cannot be
downloaded from this environment, so the map is made from GSP-Phot A0 of
ordinary stars (8 % random subset via random_index, parallax_over_error > 5):
mean A0 per HEALPix level-5 pixel (nside 32, ~1.8 deg) and per 0.1 dex of
distance 1/parallax. Only the source_id ranges (1/256 of the sky each) that
hold target LPVs are queried. GSP-Phot A0 is not used for the LPVs themselves
(it fails for cool variable stars).

Input:  data/stage3_targets.parquet (source_id)
Output: data/extmap_hp5.parquet  (hp5, dbin, n, a0_mean)
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

SID_MAX = 6_917_528_997_577_384_320
NCH = 256
Q = """SELECT FLOOR(gs.source_id/562949953421312.0) AS hp5,
 FLOOR(10*LOG10(1000.0/gs.parallax)) AS dbin, COUNT(*) AS n,
 AVG(xp.azero_gspphot) AS a0_mean
FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.ap_xp AS xp USING (source_id)
WHERE gs.source_id >= {lo} AND gs.source_id < {hi} AND gs.parallax_over_error > 5
  AND gs.random_index < 200000000 AND xp.azero_gspphot IS NOT NULL
GROUP BY hp5, dbin"""


def one(k, depth=0, lo=None, hi=None):
    cache = ROOT / "data" / "chunks_extmap"
    cache.mkdir(parents=True, exist_ok=True)
    lo = SID_MAX * k // NCH if lo is None else lo
    hi = (SID_MAX * (k + 1) // NCH if k < NCH - 1 else SID_MAX + 1) if hi is None else hi
    f = cache / f"{lo}_{hi}.parquet"
    if f.exists():
        return pd.read_parquet(f)
    try:
        d = run(Q.format(lo=lo, hi=hi)).to_pandas()
    except Exception as e:
        if depth >= 3:
            print(f"  give up {lo}: {str(e)[:60]}", flush=True)
            return pd.DataFrame()
        mid = (lo + hi) // 2
        return pd.concat([one(k, depth + 1, lo, mid), one(k, depth + 1, mid, hi)])
    d.columns = [c.lower() for c in d.columns]
    d.to_parquet(f)
    return d


def main():
    t = pd.read_parquet(ROOT / "data" / "stage3_targets.parquet", columns=["source_id"])
    ks = sorted(set((t["source_id"].astype(np.int64) // (SID_MAX // NCH + 1)).clip(0, NCH - 1)))
    print(f"{len(ks)} of {NCH} sky chunks needed", flush=True)
    with ThreadPoolExecutor(3) as ex:
        parts = list(ex.map(one, ks))
    m = pd.concat(parts, ignore_index=True)
    # a pixel may be split over two pieces -> combine
    m["s"] = m["a0_mean"] * m["n"]
    m = m.groupby(["hp5", "dbin"], as_index=False)[["n", "s"]].sum()
    m["a0_mean"] = m["s"] / m["n"]
    m.drop(columns="s").to_parquet(ROOT / "data" / "extmap_hp5.parquet")
    print(f"map cells: {len(m)}")


if __name__ == "__main__":
    main()
