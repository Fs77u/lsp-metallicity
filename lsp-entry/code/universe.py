"""Universe = GALAH DR4 bright cool giants, exactly the cuts of audit/referee5/x_galah_entry.py.
Usage: python universe.py galah_raw.parquet OUT.parquet"""
import sys
import numpy as np, pandas as pd
g = pd.read_parquet(sys.argv[1])
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[(g.parallax / g.parallax_error > 5) & (g.MKs < -4.5)].copy()
g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h
g.to_parquet(sys.argv[2]); print(len(g))
