"""Build the fixed EP sample (PREREGISTRATION.md). Usage: python ep0_sample.py GALAH_GIANTS.parquet OUT.parquet"""
import sys
import numpy as np, pandas as pd
g = pd.read_parquet(sys.argv[1])
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
ra, dec = np.radians(g.ra), np.radians(g.dec)
def sep(r0, d0):
    r0, d0 = np.radians(r0), np.radians(d0)
    return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
mc = (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
s = g[~mc & (g.parallax / g.parallax_error > 5) & (g.MKs < -4.5)].copy()
s.to_parquet(sys.argv[2]); print(len(s))
