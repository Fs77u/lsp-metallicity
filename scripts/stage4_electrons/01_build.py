"""P10 step 1: add Na, Al, K, Mn, Cr, Ni (and flags) from allStarLite to the
PR #19 LPV x APOGEE table.

input : /mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet (PR #19)
        allStarLite-dr17-synspec_rev1.fits (path as argv[1])
output: data/stage4_electrons_stars.parquet (not committed)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]
SRC = Path("/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet")
NEW = ["NA", "AL", "K", "MN", "CR", "NI", "V", "CO"]


def main(fits_path):
    s = pd.read_parquet(SRC)
    with fits.open(fits_path, memmap=True) as h:
        d = h[1].data
        cols = ["APOGEE_ID", "TELESCOPE"] + [f"{e}_FE{x}" for e in NEW for x in ("", "_ERR", "_FLAG")] \
            + ["TI_FE_ERR", "CA_FE_ERR", "C_FE_ERR", "SNR"]
        t = pd.DataFrame({c: np.asarray(d[c]).astype(str) if d[c].dtype.kind in "SU" else
                          np.asarray(d[c]).astype(np.float64 if "FLAG" not in c else np.int64)
                          for c in cols})
    t["APOGEE_ID"] = t.APOGEE_ID.str.strip(); t["TELESCOPE"] = t.TELESCOPE.str.strip()
    s["APOGEE_ID"] = s.APOGEE_ID.astype(str).str.strip(); s["TELESCOPE"] = s.TELESCOPE.astype(str).str.strip()
    t = t.rename(columns={"SNR": "SNR_lite"})
    m = s.reset_index().merge(t, on=["APOGEE_ID", "TELESCOPE"], how="left")
    # duplicates (same star in several fields): keep the row with the same SNR as PR #19's row
    m["dsnr"] = (m.SNR - m.SNR_lite).abs().fillna(1e9)
    m = m.sort_values(["index", "dsnr"]).drop_duplicates("index").set_index("index").sort_index()
    print("SNR mismatch >0.01:", int((m.dsnr > 0.01).sum()))
    m = m.drop(columns=["dsnr", "SNR_lite"])
    assert len(m) == len(s)
    print("matched:", m.NA_FE_FLAG.notna().sum(), "of", len(m))
    (ROOT / "data").mkdir(exist_ok=True)
    m.to_parquet(ROOT / "data" / "stage4_electrons_stars.parquet")


if __name__ == "__main__":
    main(sys.argv[1])
