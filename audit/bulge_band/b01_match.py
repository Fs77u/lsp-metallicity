"""Cross-match OGLE-III bulge LPVs with DR4 bulge LPVs (stage3_stars.parquet), 1 arcsec. Writes data/bb_match.parquet"""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord, match_coordinates_sky
ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('f', ROOT / 'scripts/stage3_bulge/01_fetch_xgboost.py')
f = importlib.util.module_from_spec(spec); spec.loader.exec_module(f)
cat = f.catalogue()
g = pd.read_parquet(sys.argv[1]); g = g[g.bulge.astype(bool)].reset_index(drop=True)
c1 = SkyCoord(cat.ra.values * u.deg, cat.dec.values * u.deg); c2 = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
idx, sep, _ = match_coordinates_sky(c1, c2)
cat['sep'] = sep.arcsec; m = cat[cat.sep < 1.0].copy()
gg = g.iloc[idx[cat.sep < 1.0]].reset_index(drop=True)
m = pd.concat([m.reset_index(drop=True), gg.add_prefix('g_')], axis=1)
m = m.sort_values('sep').drop_duplicates('g_source_id')
print(len(cat), 'OGLE;', len(g), 'DR4 bulge;', len(m), 'matched; types', m.type.value_counts().to_dict())
(ROOT / 'data').mkdir(exist_ok=True); m.to_parquet(ROOT / 'data/bb_match.parquet')
