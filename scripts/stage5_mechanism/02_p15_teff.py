"""P15: 温度(大きさ)型。APOGEE標本、PR #19 と同じ品質条件。"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
s = pd.read_parquet('/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet')
b = A.base(s); d = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)].copy()
d['lT'] = np.log10(d.TEFF); m = d.MKs_plx + 6
d['m1'], d['m2'], d['m3'] = m, m**2, m**3
rows = []
def fitc(covs, name, lumbin=False, dd=d):
    if lumbin:
        r = A.fit(dd, covs)
    else:
        X = np.column_stack([np.ones(len(dd))] + [dd[c].to_numpy(float) for c in ['m1', 'm2', 'm3'] + covs])
        bb, C = A.logit_fit(X, dd.lsp_dom); r = {'n': len(dd)}
        for i, c in enumerate(covs): r[c] = bb[4 + i]; r[c + '_se'] = np.sqrt(C[4 + i, 4 + i])
    r['model'] = name; rows.append(r); print(name, {k: round(v, 3) for k, v in r.items() if k != 'model'})
fitc(['FE_H'], 'P15 base (cubic MKs)')
fitc(['FE_H', 'lT'], 'P15 +log10 TEFF (cubic MKs)')
fitc(['lT'], 'ref TEFF only')
fitc(['FE_H'], 'ref base (L bins)', True); fitc(['FE_H', 'lT'], 'ref +lT (L bins)', True)
# 同金属量内で温度の効き: 金属量を3分位に分けて
for lo, hi in [(-9, -0.45), (-0.45, -0.2), (-0.2, 9)]:
    fitc(['lT'], f'ref TEFF within FE_H [{lo},{hi})', dd=d[(d.FE_H >= lo) & (d.FE_H < hi)])
pd.DataFrame(rows).to_csv('results/stage5_mechanism/p15_teff.csv', index=False)
