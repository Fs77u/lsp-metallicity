"""P20 対流マッハ数の尾根（Teff 3550 K で山形）。"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
s = pd.read_parquet('/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet')
b = A.base(s); d = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)].dropna(subset=['LOGG']).copy()
m = d.MKs_plx + 6; d['m1'], d['m2'], d['m3'] = m, m**2, m**3
d['t_lo'] = np.minimum(d.TEFF - 3550, 0) / 100; d['t_hi'] = np.maximum(d.TEFF - 3550, 0) / 100
rows = []
for covs, name in [(['FE_H', 'LOGG'], 'base(+LOGG)'), (['FE_H', 'LOGG', 't_lo', 't_hi'], 'P20 +ridge')]:
    X = np.column_stack([np.ones(len(d))] + [d[c].to_numpy(float) for c in ['m1', 'm2', 'm3'] + covs])
    bb, C = A.logit_fit(X, d.lsp_dom); r = {'model': name, 'n': len(d)}
    for i, c in enumerate(covs): r[c] = bb[4 + i]; r[c + '_se'] = np.sqrt(C[4 + i, 4 + i])
    rows.append(r); print({k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()})
print('shrink', 1 - rows[1]['FE_H'] / rows[0]['FE_H'])
print(d.groupby(pd.cut(d.TEFF, [3000, 3350, 3450, 3550, 3650, 3750, 3900, 4500])).lsp_dom.agg(['mean', 'size']))
pd.DataFrame(rows).to_csv('results/stage5_mechanism/p20_ridge.csv', index=False)
