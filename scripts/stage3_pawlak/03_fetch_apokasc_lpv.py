"""Asteroseismic-mass check, step 1: DR4 LPV entries for APOKASC-3 giants.

APOKASC catalogue v7.4.0 (Tayar & Pinsonneault, Zenodo 10.5281/zenodo.13308665;
APOKASC-3 = Pinsonneault+2025 ApJS 276, 69) gives seismic masses, radii and
APOGEE DR17 [M/H], [alpha/M], [O/Fe] for Kepler-field giants. Download it to
$APOKASC_FITS (default ~/ext/apokasc/apokasc.fits) first.

Here we pull every DR4 LPV (any score) in the HEALPix level-5 pixels that hold
APOKASC stars, with model periods/amplitudes, so step 04 can flag LSPs.
Output: data/apokasc_dr4_lpv.parquet
"""
from pathlib import Path
import os
from concurrent.futures import ThreadPoolExecutor
import sys

import numpy as np
import pandas as pd
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

FITS = os.environ.get("APOKASC_FITS", str(Path.home() / "ext/apokasc/apokasc.fits"))
ADQL = """
SELECT lpv.source_id, lpv.score_lpv, lpv.model_phot_frequency, lpv.model_g_amplitude,
       lpv.model_rv_amplitude
FROM gaiadr4.vari_long_period_variable AS lpv
WHERE lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""


def main():
    t = Table.read(FITS)
    sid = np.array([int(s) if s.strip().isdigit() else -1
                    for s in np.asarray(t["GAIAEDR3_SOURCE_ID"]).astype(str)])
    pix = np.unique(sid[sid > 0] // 2**49)
    print(f"{len(pix)} level-5 pixels")
    cache = ROOT / "data" / "chunks_apokasc"
    cache.mkdir(parents=True, exist_ok=True)

    def one(p):
        f = cache / f"{p}.parquet"
        if not f.exists():
            d = run(ADQL.format(lo=int(p) * 2**49, hi=(int(p) + 1) * 2**49)).to_pandas()
            d.columns = [c.lower() for c in d.columns]
            d.to_parquet(f)
        return pd.read_parquet(f)

    with ThreadPoolExecutor(8) as ex:      # ~40 s per pixel on the archive
        parts = list(ex.map(one, pix))
    df = pd.concat(parts, ignore_index=True)
    df.to_parquet(ROOT / "data" / "apokasc_dr4_lpv.parquet")
    print(f"wrote {len(df)} LPVs; APOKASC matches: {np.isin(df.source_id, sid).sum()}")


if __name__ == "__main__":
    main()
