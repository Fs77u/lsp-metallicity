"""Missing metal-rich giants (Lu+2026) vs. variability bias, step 1: Gaia DR3 giants with XGBoost [M/H].

Mirrors Lu et al. 2026 (arXiv:2608.06204) II.1: Gaia DR3 photometry/astrometry, parallax_over_error > 5,
d < 4 kpc, Andrae+2023 XGBoost [M/H] (external.xgboost_table1). Loose pre-cuts here (observed BP-RP > 1,
observed M_G < 4, XGBoost logg < 3.8 -- the logg pre-cut makes the join ~3x faster; giants of the
Lu+2026 CMD box have logg < 3.6); the exact giant selection is done after the extinction correction (02_build.py).
The sky is split into NCH source_id ranges (anonymous TAP jobs stop at ~60 s); a range that fails is split in two.
Output: missing_giants/data/giants_dr3.parquet
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

SID_MAX = 6_917_528_997_577_384_320
NCH = 512
D = ROOT / "missing_giants" / "data"
CACHE = D / "chunks"
Q = """SELECT g.source_id, g.l, g.b, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag,
 g.phot_rp_mean_mag, g.phot_g_mean_flux_over_error, g.phot_g_n_obs, g.phot_rp_mean_flux_over_error, g.phot_rp_n_obs,
 g.ruwe, g.phot_variable_flag, g.non_single_star, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost
FROM external.xgboost_table1 AS x JOIN gaiadr3.gaia_source AS g ON x.source_id=g.source_id
WHERE x.source_id >= {lo} AND x.source_id < {hi} AND x.logg_xgboost < 3.8 AND g.parallax > 0.25 AND g.parallax_over_error > 5
 AND g.bp_rp > 1.0 AND g.parallax < 100*POWER(10.0,(4-g.phot_g_mean_mag)/5.0)"""


def fetch(lo, hi, depth=0):
    f = CACHE / f"{lo}_{hi}.parquet"
    if f.exists():
        return pd.read_parquet(f)
    for _ in range(3 if depth < 6 else 6):
        try:
            df = run(Q.format(lo=lo, hi=hi), sync=True).to_pandas()
            if len(df) >= 50000:  # sync results are capped at 50,000 rows: split the range
                print(depth, lo, "row cap, splitting", flush=True)
                break
            df.to_parquet(f)
            return df
        except Exception as e:  # noqa: BLE001
            msg = str(e)
            print(depth, lo, msg[-120:].replace("\n", " "), flush=True)
            if depth < 6 and ("time" in msg.lower() or "abort" in msg.lower() or "limit" in msg.lower()):
                break
    if depth >= 6:
        return None
    mid = (lo + hi) // 2
    a, b = fetch(lo, mid, depth + 1), fetch(mid, hi, depth + 1)
    return pd.concat([x for x in (a, b) if x is not None], ignore_index=True)


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    edges = [SID_MAX * k // NCH for k in range(NCH)] + [SID_MAX + 1]
    with ThreadPoolExecutor(12) as ex:
        res = list(ex.map(lambda k: fetch(edges[k], edges[k + 1]), range(NCH)))
    df = pd.concat([r for r in res if r is not None], ignore_index=True).drop_duplicates("source_id")
    df.to_parquet(D / "giants_dr3.parquet")
    print("rows", len(df), "missing chunks", sum(r is None for r in res))


if __name__ == "__main__":
    main()
