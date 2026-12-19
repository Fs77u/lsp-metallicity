"""EXPLORATORY (not pre-registered): catalogue-entry slope in GALAH DR4.
logit P(GALAH bright cool giant is a DR4 LPV with score_lpv>=3) = M_Ks bins + beta_entry [Fe/H].
Usage: python x_galah_entry.py GALAH_RAW GALAH_LPV OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from t_common import beta  # noqa: E402
g = pd.read_parquet(sys.argv[1]); L = pd.read_parquet(sys.argv[2])
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[(g.parallax / g.parallax_error > 5) & (g.MKs < -4.5)]
lpv3 = set(L.source_id[L.score_lpv >= 3].astype(np.int64)); lpvany = set(L.source_id.astype(np.int64))
g["y"] = g.gaiadr3_source_id.astype(np.int64).isin(lpv3).astype(float)
g["ya"] = g.gaiadr3_source_id.astype(np.int64).isin(lpvany).astype(float)
g["FE"] = g.fe_h
out = {"n giants": int(len(g)), "LPV score>=3 fraction": float(g.y.mean()),
       "beta_entry (score>=3)": beta(g), "beta_entry (any score)": beta(g, y="ya"),
       "beta_entry, Teff>3500": beta(g[g.teff > 3500])}
Path(sys.argv[3]).write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
