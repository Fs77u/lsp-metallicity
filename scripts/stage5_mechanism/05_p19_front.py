"""P19 再結合前線の露出（Teff段差）。"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
s = pd.read_parquet('/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet')
b = A.base(s); d = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)].dropna(subset=['LOGG']).copy()
m = d.MKs_plx + 6; d['m1'], d['m2'], d['m3'] = m, m**2, m**3; d['step'] = (d.TEFF > 3600).astype(float)
rows = []
for covs, name in [(['FE_H', 'LOGG'], 'P19 base(+LOGG)'), (['FE_H', 'LOGG', 'step'], 'P19 +step'), (['FE_H'], 'ref base')]:
    X = np.column_stack([np.ones(len(d))] + [d[c].to_numpy(float) for c in ['m1', 'm2', 'm3'] + covs])
    bb, C = A.logit_fit(X, d.lsp_dom); r = {'model': name, 'n': len(d)}
    for i, c in enumerate(covs): r[c] = bb[4 + i]; r[c + '_se'] = np.sqrt(C[4 + i, 4 + i])
    rows.append(r); print(r)
pd.DataFrame(rows).to_csv('results/stage5_mechanism/p19_front.csv', index=False)
