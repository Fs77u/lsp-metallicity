"""P25 part A follow-up: extend the P21 selection down to catalogue LSP amplitude 0.02 mag (was 0.04) so that a
sample selected on the fitted sinusoidal amplitude A1 is complete (the catalogue amplitude includes harmonic power).
Same cuts otherwise; all SMC and a random LMC subset (same ratio as P21). Writes ~/ogle3/p25_lowamp_sel.csv"""
import numpy as np, pandas as pd, pathlib, urllib.request
from concurrent.futures import ThreadPoolExecutor
D = pathlib.Path.home() / 'ogle3'; DM = {'lmc': 18.48, 'smc': 18.98}
cols = ['id', 'I', 'V', 'P1', 'A1', 'P2', 'A2', 'P3', 'A3']
c = pd.concat([pd.read_csv(D / f'{g}_{f}.dat', sep=r'\s+', header=None, names=cols, na_values=['-99.99', '-99.999'])
               .assign(gal=g, cls=f) for g in ['lmc', 'smc'] for f in ['OSARGs', 'SRVs']])
c['M_I'] = c.I - c.gal.map(DM)
Ps = np.where(c[['P2', 'P3']].to_numpy() > 8, c[['P2', 'P3']].to_numpy(), np.nan)
c['P_s'] = np.nanmin(Ps, axis=1)
sel = c[(c.P1 > 250) & (c.P1 < 1500) & (c.P1 >= 5 * c.P_s) & (c.M_I > -4.6) & (c.M_I < -3.0) &
        (c.A1 >= 0.02) & (c.A1 < 0.04)].copy()
print(sel.groupby('gal').size())
nl = int(round((sel.gal == 'smc').sum() * 2500 / 562))
sel = pd.concat([sel[sel.gal == 'smc'], sel[sel.gal == 'lmc'].sample(min(nl, (sel.gal == 'lmc').sum()), random_state=25)])
sel.to_csv(D / 'p25_lowamp_sel.csv', index=False)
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
