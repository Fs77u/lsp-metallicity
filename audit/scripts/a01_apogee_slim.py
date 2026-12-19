"""Audit step 1: slim APOGEE DR17 allStarLite + astroNN VAC (independent of project code).

Inputs (download, ~2.5 GB total):
  https://data.sdss.org/sas/dr17/apogee/spectro/aspcap/dr17/synspec_rev1/allStarLite-dr17-synspec_rev1.fits
  https://data.sdss.org/sas/dr17/env/APOGEE_ASTRO_NN/apogee_astroNN-DR17.fits  (row-aligned with allStar)
Usage: python a01_apogee_slim.py RAW_DIR OUT_DIR
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits

raw, out = Path(sys.argv[1]), Path(sys.argv[2])
COLS = ["APOGEE_ID", "TELESCOPE", "FIELD", "RA", "DEC", "GLON", "GLAT", "J", "H", "K", "AK_TARG", "AK_WISE",
        "NVISITS", "SNR", "STARFLAG", "ASPCAPFLAG", "EXTRATARG", "VSCATTER", "MIN_H", "MAX_H",
        "GAIAEDR3_SOURCE_ID", "GAIAEDR3_PARALLAX", "GAIAEDR3_PARALLAX_ERROR", "GAIAEDR3_PHOT_G_MEAN_MAG",
        "ASPCAP_CHI2", "TEFF", "TEFF_ERR", "LOGG", "LOGG_ERR", "TEFF_SPEC", "LOGG_SPEC", "M_H", "M_H_ERR",
        "ALPHA_M", "VMICRO", "VMACRO", "FE_H", "FE_H_SPEC", "FE_H_ERR", "FE_H_FLAG",
        "C_FE", "C_FE_FLAG", "N_FE", "N_FE_FLAG", "O_FE", "O_FE_FLAG", "MG_FE", "MG_FE_FLAG", "SI_FE",
        "CA_FE", "AL_FE", "MN_FE", "NI_FE", "PARAMFLAG", "MEMBERFLAG", "MEMBER"]
with fits.open(raw / "allStarLite.fits", memmap=True) as h:
    d = h[1].data
    a = {}
    for c in COLS:
        v = d[c]
        if v.ndim > 1:
            continue
        a[c] = v.astype(v.dtype.newbyteorder("=")) if v.dtype.byteorder not in ("=", "|") else v
    a = pd.DataFrame(a)
for c in a.columns:
    if a[c].dtype.kind == "S":
        a[c] = a[c].str.decode("ascii").str.strip()
with fits.open(raw / "astroNN.fits", memmap=True) as h:
    n = h[1].data
    names = n.columns.names
    pick = [c for c in ["weighted_dist", "weighted_dist_error", "age_lowess_correct", "age_total_error",
                        "e", "zmax", "APOGEE_ID"] if c in names]
    nn = pd.DataFrame({("nn_" + c if c != "APOGEE_ID" else "NN_ID"): np.asarray(n[c]).astype(
        np.asarray(n[c]).dtype.newbyteorder("=")) if np.asarray(n[c]).dtype.kind != "S" else np.asarray(n[c])
        for c in pick})
assert len(nn) == len(a), (len(nn), len(a))
if "NN_ID" in nn:
    ids = nn.NN_ID.str.decode("ascii").str.strip() if nn.NN_ID.dtype == object else nn.NN_ID
    mism = (ids.to_numpy() != a.APOGEE_ID.to_numpy()).sum()
    print("astroNN row alignment mismatches:", mism)
    nn = nn.drop(columns="NN_ID")
a = pd.concat([a, nn], axis=1)
for c in a.columns:
    if a[c].dtype.kind == "f":
        a.loc[a[c] < -9000, c] = np.nan
a.to_parquet(out / "apogee_slim.parquet")
print(a.shape, "rows written; with Gaia EDR3 id:", (a.GAIAEDR3_SOURCE_ID > 0).sum())
