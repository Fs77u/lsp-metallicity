"""Stage 2 (metallicity effect), step 3: independent spectroscopic [M/H] from RAVE DR6.

APOGEE (VizieR III/286) and CDS XMatch did not answer from the analysis
environment on 2026-12-14 (CDS outage), so the direct survey check uses RAVE
DR6 (R~7500 ground-based spectra), served by the Gaia archive with a DR3
cross-match. Calibrated MADERA [M/H] and GAUGUIN [Fe/H] are both kept.
Output: data/rave.parquet
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.source_id, r.m_h_cal_madera, r.m_h_error_madera, r.fe_h_gauguin,
       r.fe_h_error_gauguin, r.teff_bdasp, r.logg_bdasp, r.mass_bdasp, r.snr_med_sparv
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
JOIN gaiadr3.ravedr6_best_neighbour AS xm ON xm.source_id = lpv.source_id
JOIN external.ravedr6 AS r ON r.rave_obs_id = xm.original_ext_source_id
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
    n = 16
    edges = [SID_MAX * i // n for i in range(n)] + [SID_MAX + 1]
    parts = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        parts += fetch(lo, hi)
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df.to_parquet(ROOT / "data" / "rave.parquet")
    print(f"{len(df)} rows, {df['source_id'].nunique()} stars")


if __name__ == "__main__":
    main()
