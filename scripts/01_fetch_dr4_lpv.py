"""Step 1: fetch the Galactic volume-limited DR4 LPV sample with metallicities.

Sample definition follows Mowlavi et al. (2026, arXiv:2612.06074, Sect. 4.1),
which chose it to stay unbiased for Miras:
    score_lpv >= 3, parallax > 1/3 mas (nominal 3 kpc), parallax_over_error > 5
(their sample: 33 278 stars).

Metallicity: GSP-Spec [M/H] is the primary source (decision 2026-12-14),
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
       ap.teff_gspspec, ap.logg_gspspec, ap.mh_gspspec, ap.flags_gspspec,
       ap.mh_gspphot, ap.teff_gspphot
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs USING (source_id)
LEFT OUTER JOIN gaiadr4.astrophysical_parameters AS ap USING (source_id)
WHERE lpv.score_lpv >= 3
  AND gs.parallax > 0.3333
  AND gs.parallax_over_error > 5
"""


def main():
    run(ADQL, ROOT / "data" / "dr4_lpv_3kpc.parquet")


if __name__ == "__main__":
    main()
