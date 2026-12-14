"""Fetch all Gaia DR4 LPVs with >= 2 fundamental periods (all sky, incl. Magellanic Clouds).

Only the columns needed for period-ratio work are pulled, so the full catalogue fits
in modest chunks under the anonymous 60 s job limit.

Usage:  python scripts/stage2_ratio/20_fetch_dr4_multiperiod.py
Output: data/dr4_lpv_multiperiod.parquet (not committed)
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.source_id, lpv.score_lpv, lpv.chemical_type,
       lpv.model_phot_num_frequencies, lpv.model_phot_frequency,
       lpv.model_phot_frequency_error, lpv.model_g_amplitude, lpv.model_g_amplitude_error,
       lpv.model_phot_multiband_info, lpv.model_g_mean_mag, lpv.model_g_qr5_residuals,
       gs.ra, gs.dec, gs.parallax, gs.parallax_over_error, gs.ruwe,
       gs.phot_g_mean_mag, gs.bp_rp, gs.phot_g_n_obs
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs USING (source_id)
WHERE lpv.model_phot_num_frequencies >= 4
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""
N_CHUNKS = 64
SID_MAX = 6_917_528_997_577_384_320


def main():
    import pandas as pd
    cache = ROOT / "data" / "chunks_multiperiod"
    cache.mkdir(parents=True, exist_ok=True)

    def fetch(lo, hi, depth=0):
        f = cache / f"{lo}_{hi}.parquet"
        if f.exists():
            d = pd.read_parquet(f)
            if len(d) < 50000:
                return [d]
            f.unlink()
        try:
            d = run(ADQL.format(lo=lo, hi=hi)).to_pandas()
            if len(d) >= 50000:            # archive row cap reached -> result truncated
                raise RuntimeError("row cap")
        except Exception as e:             # 60 s limit or drop -> split the range
            if depth >= 8:
                raise
            print(f"  split {lo}-{hi} ({str(e)[:60]})")
            mid = (lo + hi) // 2
            return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)
        d.to_parquet(f)
        return [d]

    edges = [SID_MAX * i // N_CHUNKS for i in range(N_CHUNKS)] + [SID_MAX + 1]
    parts = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        parts += fetch(lo, hi)
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    out = ROOT / "data" / "dr4_lpv_multiperiod.parquet"
    df.to_parquet(out)
    print(f"wrote {out}: {len(df)} rows")


if __name__ == "__main__":
    main()
