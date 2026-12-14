"""Step 1: fetch the Galactic volume-limited DR4 LPV sample with metallicities.

Sample definition follows Mowlavi et al. (2026, arXiv:2612.06074, Sect. 4.1),
which chose it to stay unbiased for Miras:
    score_lpv >= 3, parallax > 1/3 mas (nominal 3 kpc), parallax_over_error > 5
(their sample: 33 278 stars).

Metallicity: calibrated GSP-Spec [M/H] (gaiadr4.ap_rvs) is the primary source (decision 2026-12-14),
GSP-Phot [M/H] kept for comparison only. APOGEE check is a separate step.

Usage:  python scripts/01_fetch_dr4_lpv.py
Output: data/dr4_lpv_3kpc.parquet  (not committed; ~10 MB)
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.*,
       gs.ra, gs.dec, gs.l, gs.b,
       gs.parallax, gs.parallax_error, gs.parallax_over_error, gs.ruwe,
       gs.pmra, gs.pmdec, gs.radial_velocity,
       gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag,
       gs.phot_g_n_obs,
       rvs.teff_gspspec_calib AS teff_gspspec, rvs.logg_gspspec_calib AS logg_gspspec,
       rvs.mh_gspspec_calib AS mh_gspspec,
       rvs.mh_gspspec_lower_calib AS mh_gspspec_lower,
       rvs.mh_gspspec_upper_calib AS mh_gspspec_upper,
       rvs.flags_gspspec,
       xp.mh_gspphot, xp.teff_gspphot
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs USING (source_id)
LEFT OUTER JOIN gaiadr4.ap_rvs AS rvs USING (source_id)
LEFT OUTER JOIN gaiadr4.ap_xp AS xp USING (source_id)
WHERE lpv.score_lpv >= 3
  AND gs.parallax > 0.3333
  AND gs.parallax_over_error > 5
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""

# The anonymous Gaia archive aborts jobs after 60 s, so the sky is split into
# source_id (HEALPix-ordered) ranges and the pieces are concatenated.
N_CHUNKS = 32
SID_MAX = 6_917_528_997_577_384_320


def main():
    import pandas as pd
    cache = ROOT / "data" / "chunks"
    cache.mkdir(parents=True, exist_ok=True)

    def fetch(lo, hi, depth=0):
        f = cache / f"{lo}_{hi}.parquet"
        if f.exists():
            return [pd.read_parquet(f)]
        try:
            d = run(ADQL.format(lo=lo, hi=hi)).to_pandas()
        except RuntimeError as e:          # 60 s limit hit -> split the range
            if depth >= 6:
                raise
            print(f"  split {lo}-{hi} ({str(e)[:40]})")
            mid = (lo + hi) // 2
            return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)
        d.to_parquet(f)
        return [d]

    edges = [SID_MAX * i // N_CHUNKS for i in range(N_CHUNKS)] + [SID_MAX + 1]
    parts = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        parts += fetch(lo, hi)
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]   # archive returns SOURCE_ID
    out = ROOT / "data" / "dr4_lpv_3kpc.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out)
    print(f"wrote {out}: {len(df)} rows")


if __name__ == "__main__":
    main()
