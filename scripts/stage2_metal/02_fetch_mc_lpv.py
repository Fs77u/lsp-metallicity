"""Stage 2 (metallicity effect), step 2: DR4 LPVs in the Magellanic Clouds.

Fetched by source_id ranges of the HEALPix (nside 32, nested) pixels that
cover each Cloud (source_id // 2**35 is the level-12 HEALPix index), which the
archive answers fast; positional and kinematic membership is applied locally
in 07_mc_compare.py:
  LMC: within 8 deg of (80.89, -69.76), |pm - (1.85, 0.30)| < 1 mas/yr
  SMC: within 4 deg of (13.19, -72.83), |pm - (0.73, -1.23)| < 1 mas/yr
  parallax_over_error < 5
Output: data/mc_lpv.parquet
"""
from pathlib import Path
import sys

import astropy.units as u
import pandas as pd
from astropy_healpix import HEALPix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

CLOUDS = {
    "LMC": dict(ra=80.89, dec=-69.76, r=8.0, pmra=1.85, pmdec=0.30),
    "SMC": dict(ra=13.19, dec=-72.83, r=4.0, pmra=0.73, pmdec=-1.23),
}
LEVEL = 5
SHIFT = 2 ** 35 * 4 ** (12 - LEVEL)
ADQL = """
SELECT lpv.source_id, lpv.score_lpv, lpv.chemical_type,
       lpv.model_phot_num_frequencies, lpv.model_phot_frequency, lpv.model_g_amplitude,
       lpv.model_rv_amplitude, lpv.model_g_qr5_residuals,
       gs.ra, gs.dec, gs.pmra, gs.pmdec, gs.parallax, gs.parallax_over_error,
       gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.phot_g_n_obs,
       x.mh_xgboost
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
LEFT OUTER JOIN external.xgboost_table1 AS x ON x.source_id = lpv.source_id
WHERE lpv.score_lpv >= 3 AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""


def fetch(lo, hi, depth=0):
    try:
        return [run(ADQL.format(lo=lo, hi=hi)).to_pandas()]
    except RuntimeError:
        if depth >= 6:
            raise
        mid = (lo + hi) // 2
        return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)


def main():
    hp = HEALPix(nside=2 ** LEVEL, order="nested")
    cache = ROOT / "data" / "mc_chunks"
    cache.mkdir(parents=True, exist_ok=True)
    parts = []
    for name, c in CLOUDS.items():
        for p in sorted(hp.cone_search_lonlat(c["ra"] * u.deg, c["dec"] * u.deg, (c["r"] + 1) * u.deg)):
            f = cache / f"{p}.parquet"
            if not f.exists():
                pd.concat([d.to_pandas() if hasattr(d, "to_pandas") else d
                           for d in fetch(int(p) * SHIFT, (int(p) + 1) * SHIFT)]).to_parquet(f)
            parts.append(pd.read_parquet(f))
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df = df.drop_duplicates("source_id")
    df.to_parquet(ROOT / "data" / "mc_lpv.parquet")
    print(f"{len(df)} LPVs in the Cloud regions")


if __name__ == "__main__":
    main()
