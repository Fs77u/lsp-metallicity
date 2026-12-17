"""P25 part C: OGLE-III Galactic bulge (nearly single-age, so mass is roughly fixed) -- LSP second-harmonic ratio vs
XGBoost [M/H], with the same I-band flux harmonic fit as the Magellanic-Cloud part.
Needs data/bulge_lpv_xgb.parquet and data/bulge_lpv_ir.parquet (scripts/stage3_bulge/01, 02) and ~/ogle/blg.
Two selections are run:
  'prereg'   : catalogue LSP amplitude >= 0.04 mag (as registered)
  'complete' : catalogue LSP amplitude >= 0.02 mag and fitted sinusoidal A1 >= 0.012 (flux) -- added after part A showed
               that the catalogue amplitude contains harmonic power, so a catalogue-amplitude cut is not complete in A1.
Writes results/stage6_harmonic/bulge_stars.csv, bulge_fits.csv
"""
import sys, pathlib, urllib.request, numpy as np, pandas as pd, statsmodels.formula.api as smf
from concurrent.futures import ThreadPoolExecutor
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
spec_src = open(ROOT / 'scripts/stage3_bulge/03_bulge_lsp.py').read()
ns = {'__file__': str(ROOT / 'scripts/stage3_bulge/03_bulge_lsp.py')}; exec(spec_src.split('def main')[0], ns); prepare = ns['prepare']
LC = pathlib.Path.home() / 'ogle' / 'blg' / 'lc'; LC.mkdir(parents=True, exist_ok=True)
OUT = ROOT / 'results/stage6_harmonic'

d = prepare()
P = d[['P1', 'P2', 'P3']].to_numpy(float); A = d[['A1', 'A2', 'A3']].to_numpy(float)
Ps = np.nanmin(np.where(P > 8, P, np.nan), axis=1)
lsp = (P >= 150) & (P <= 1500) & (P >= 5 * Ps[:, None])
k = np.nanargmax(np.where(lsp, A, -1), axis=1)
d['P_lsp'] = P[np.arange(len(d)), k]; d['Acat'] = A[np.arange(len(d)), k]; d['has'] = lsp.any(1)
d['others'] = [[q for j, q in enumerate(row) if j != kk and np.isfinite(q) and q > 8] for row, kk in zip(P, k)]
e = d[d.has & (d.dK >= 0) & (d.dK < 1.8) & (d.Acat >= 0.02)].copy()
print(len(e), 'bulge LSP stars (catalogue A>=0.02, 0<=dK<1.8)')
e['q'] = pd.qcut(e.mh, 5, labels=False)
e = e.groupby('q', group_keys=False).apply(lambda g: g.sample(min(len(g), 700), random_state=25))


def get(i):
    p = LC / f'{i}.dat'
    if p.exists() and p.stat().st_size > 0: return 1
    for _ in range(4):
        try:
            p.write_bytes(urllib.request.urlopen(f'https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/blg/lpv/phot/I/{i}.dat', timeout=60).read()); return 1
        except Exception: pass
    return 0


with ThreadPoolExecutor(12) as ex: print('fetched', sum(ex.map(get, e.id)), 'of', len(e))
src = open(ROOT / 'scripts/stage6_harmonic/01_mc_robust.py').read().split('rows = []')[0]
g = {}; exec(src.replace("sel = pd.read_csv(D / 'p21_sel.csv')", "sel = None"), g); fit = g['fit']
rows = []
for r in e.itertuples():
    p = LC / f'{r.id}.dat'
    if not p.exists() or p.stat().st_size == 0: continue
    lc = np.loadtxt(p, usecols=(0, 1)); t, y = lc[:, 0], lc[:, 1]
    m = np.abs(y - np.median(y)) < 1.0; t, y = t[m], y[m]
    if len(t) < 50: continue
    x = 10 ** (-0.4 * (y - np.median(y)))
    f, *_ = fit(t, x, r.P_lsp, r.others if r.others else [], nh_other=1)
    rows.append(dict(id=r.id, mh=r.mh, dK=r.dK, M_K=r.M_K, A_K=r.A_K, VI=r.V - r.I, P_lsp=r.P_lsp, Acat=r.Acat, n=len(t), **f))
o = pd.DataFrame(rows)
o['Rd'] = np.sqrt(np.clip(o.A2 ** 2 - o.sA2 ** 2, 0, None)) / o.A1; o['snr'] = o.A1 / o.sA1
o['lA'], o['ls'], o['lP'] = np.log10(o.A1), np.log10(o.snr), np.log10(o.P_lsp)
o = o[o.snr >= 5]
o.to_csv(OUT / 'bulge_stars.csv', index=False)
res = []
for lab, c in [('prereg: catalogue A>=0.04', o.Acat >= 0.04), ('complete: fitted A1>=0.012', o.A1 >= 0.012),
               ('complete: fitted A1>=0.025', o.A1 >= 0.025)]:
    s = o[c].dropna(subset=['VI'])
    for F in ['Rd ~ mh + lA + ls + M_K + lP + VI + A_K', 'Rd ~ mh + M_K + lP + VI + A_K']:
        m = smf.ols(F, s).fit(cov_type='HC3'); b, se = m.params.mh, m.bse.mh
        v = 'PASS' if (b <= -0.04 and b / se <= -3) else ('FAIL' if (b >= 0 or (b + 1.96 * se > -0.02 and b - 1.96 * se > -0.06)) else 'GREY')
        res.append(dict(sample=lab, model=F, n=len(s), b=b, se=se, z=b / se, verdict=v))
R = pd.DataFrame(res); print(R.round(4).to_string()); R.to_csv(OUT / 'bulge_fits.csv', index=False)
s = o[o.A1 >= 0.012]
print(s.groupby(pd.qcut(s.mh, 5)).agg(n=('Rd', 'size'), Rd=('Rd', 'median'), A1=('A1', 'median')).round(3))
