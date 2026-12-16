"""P21 step 1: select OGLE-III LMC/SMC LSP stars and fetch their I-band light curves (container ~/ogle3)."""
import numpy as np, pandas as pd, pathlib, urllib.request
from concurrent.futures import ThreadPoolExecutor
D = pathlib.Path.home() / 'ogle3'; DM = {'lmc': 18.48, 'smc': 18.98}
cols = ['id', 'I', 'V', 'P1', 'A1', 'P2', 'A2', 'P3', 'A3']
rows = []
for g in ['lmc', 'smc']:
    for f in ['OSARGs', 'SRVs']:
        t = pd.read_csv(D / f'{g}_{f}.dat', sep=r'\s+', header=None, names=cols, na_values=['-99.99', '-99.999'])
        t['gal'], t['cls'] = g, f; rows.append(t)
c = pd.concat(rows); c['M_I'] = c.I - c.gal.map(DM)
Ps = np.where(c[['P2', 'P3']].to_numpy() > 8, c[['P2', 'P3']].to_numpy(), np.nan)
c['P_s'] = np.nanmin(Ps, axis=1)
sel = c[(c.P1 > 250) & (c.P1 < 1500) & (c.P1 >= 5 * c.P_s) & (c.M_I > -4.6) & (c.M_I < -3.0) & (c.A1 >= 0.04)].copy()
print(sel.groupby('gal').size())
rng = np.random.default_rng(21)
sel = pd.concat([sel[sel.gal == 'smc'], sel[sel.gal == 'lmc'].sample(min(2500, (sel.gal == 'lmc').sum()), random_state=21)])
sel.to_csv(D / 'p21_sel.csv', index=False)
(D / 'lc').mkdir(exist_ok=True)
def get(r):
    p = D / 'lc' / f'{r.id}.dat'
    if p.exists() and p.stat().st_size > 0: return 1
    for k in range(4):
        try:
            u = f'https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/{r.gal}/lpv/phot/I/{r.id}.dat'
            p.write_bytes(urllib.request.urlopen(u, timeout=60).read()); return 1
        except Exception: pass
    return 0
with ThreadPoolExecutor(12) as ex: ok = sum(ex.map(get, sel.itertuples()))
print('fetched', ok, 'of', len(sel))
