"""Build data/bulge_lpv_xgb.parquet from the hp7 pixels of scripts/stage3_bulge/01 already cached (subset of the
original 160 random pixels; the full fetch takes ~3 h at the archive's current speed). Same 1-arcsec match."""
import importlib.util
from pathlib import Path
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord, match_coordinates_sky
from astropy_healpix import HEALPix
ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('f', ROOT / 'scripts/stage3_bulge/01_fetch_xgboost.py'); f = importlib.util.module_from_spec(spec); spec.loader.exec_module(f)
cat = f.catalogue(); hp = HEALPix(nside=2 ** f.LEVEL, order='nested', frame='icrs')
cat['pix'] = hp.skycoord_to_healpix(SkyCoord(cat.ra.values * u.deg, cat.dec.values * u.deg))
files = sorted((ROOT / 'data/bulge_chunks').glob('*.parquet')); pick = [int(p.stem) for p in files]
g = pd.concat([pd.read_parquet(p) for p in files]); g.columns = [c.lower() for c in g.columns]
sub = cat[cat.pix.isin(pick)].reset_index(drop=True)
idx, sep, _ = match_coordinates_sky(SkyCoord(sub.ra.values * u.deg, sub.dec.values * u.deg), SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg))
gg = g.iloc[idx].reset_index(drop=True).add_prefix('gaia_'); sub = pd.concat([sub, gg], axis=1); sub.loc[sep.arcsec >= 1, gg.columns] = np.nan; sub['sep'] = sep.arcsec
sub.to_parquet(ROOT / 'data/bulge_lpv_xgb.parquet'); print(len(pick), 'pixels;', len(sub), 'LPVs; with XGBoost', sub.gaia_mh_xgboost.notna().sum())
