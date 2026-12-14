"""Stage 2 / mass loss, step 1: DR4 LPV 3 kpc sample + AllWISE + 2MASS + FLAME.

Same sample as scripts/01_fetch_dr4_lpv.py (score_lpv >= 3, parallax > 1/3 mas,
parallax_over_error > 5), with the infrared photometry attached inside the
Gaia archive:

  DR4 source --(gaiadr4.dr3_neighbourhood, probable_match)--> DR3 source
     --(gaiadr3.allwise_best_neighbour)--> AllWISE designation
Joining gaiadr1.allwise_original_valid inside the archive exceeds the 60 s
anonymous limit, so the AllWISE (+2MASS) photometry itself is fetched from
IRSA in step 01b by position (Gaia DR3 best-neighbour designation kept to
check the match).

Also FLAME mass / luminosity / age from gaiadr4.ap_xp (needed to separate a
metallicity effect from a mass effect).

Usage:  python scripts/stage2_massloss/01_fetch_lpv_wise.py
Output: data/dr4_lpv_3kpc_base.parquet (not committed)
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.source_id, lpv.score_lpv, lpv.chemical_type,
       lpv.model_phot_frequency, lpv.model_g_amplitude, lpv.model_rp_amplitude,
       lpv.model_bp_amplitude, lpv.model_rv_amplitude, lpv.model_phot_num_frequencies,
       lpv.model_g_qr5_residuals,
       gs.ra, gs.dec, gs.l, gs.b,
       gs.parallax, gs.parallax_error, gs.parallax_over_error, gs.ruwe,
       gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.phot_g_n_obs,
       rvs.mh_gspspec_calib AS mh_gspspec, rvs.flags_gspspec,
       xp.mh_gspphot, xp.teff_gspphot, xp.ag_gspphot,
       xp.mass_flame, xp.mass_flame_lower, xp.mass_flame_upper,
       xp.lum_flame, xp.age_flame, xp.evolstage_flame, xp.flags_flame,
       nb.dr3_source_id,
       awx.original_ext_source_id AS allwise_designation, awx.angular_distance AS wise_sep_gaia
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr4.ap_rvs AS rvs ON rvs.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr4.ap_xp AS xp ON xp.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr4.dr3_neighbourhood AS nb
       ON nb.source_id = lpv.source_id AND nb.probable_match = 'true'
LEFT OUTER JOIN gaiadr3.allwise_best_neighbour AS awx ON awx.source_id = nb.dr3_source_id
WHERE lpv.score_lpv >= 3
  AND gs.parallax > 0.3333
  AND gs.parallax_over_error > 5
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""

N_CHUNKS = 64
SID_MAX = 6_917_528_997_577_384_320


def main():
    import pandas as pd
    cache = ROOT / "data" / "chunks_ir"
    cache.mkdir(parents=True, exist_ok=True)

    def fetch(lo, hi, depth=0):
        f = cache / f"{lo}_{hi}.parquet"
        if f.exists():
            return [pd.read_parquet(f)]
        try:
            d = run(ADQL.format(lo=lo, hi=hi)).to_pandas()
        except RuntimeError as e:          # 60 s limit -> split
            if depth >= 7:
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
    # a DR4 source can have >1 probable DR3 match: keep the first (rare)
    n0 = len(df)
    df = df.drop_duplicates("source_id")
    out = ROOT / "data" / "dr4_lpv_3kpc_base.parquet"
    df.to_parquet(out)
    print(f"wrote {out}: {len(df)} rows (dropped {n0 - len(df)} duplicate matches)")


if __name__ == "__main__":
    main()
