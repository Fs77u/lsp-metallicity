"""P16: 速度のばらつき（対流の勢いの代理）。docs/stage5_mechanism_prereg.md 第2部。"""
import numpy as np, pandas as pd, statsmodels.api as sm
rng = np.random.default_rng(16)
s = pd.read_parquet('/mnt/project-files/stage3_agb/stage3_stars.parquet')
a = pd.read_csv('/mnt/project-files/anomaly-data/lpv_scored.csv.gz', usecols=['source_id', 'f_mm_rvscatter', 'f_log_rvamp'])
d = s.merge(a, on='source_id')
q = d[(d.M_RP > -3.8) & (d.M_RP < -2) & ~d.mc.astype(bool) & ~d.bulge.astype(bool) & ~d.ell.astype(bool)
      & d.mh_xgboost.notna() & (d.parallax_over_error > 5) & (d.a_dom < 0.4)].copy()
rvamp = 10**q.f_log_rvamp; sd = 10**q.f_mm_rvscatter * (rvamp + 0.1)
q['ls'] = np.log10(np.sqrt(np.maximum(sd**2 - rvamp**2 / 2, 0.01)))
q = q[np.isfinite(q.ls)]
def X(df, extra=()):
    m = df.M_RP + 2.9; g = df.phot_g_mean_mag - 11
    c = {'mh': df.mh_xgboost, 'm1': m, 'm2': m**2, 'm3': m**3, 'g1': g, 'g2': g**2, 'g3': g**3}
    for e in extra: c[e] = df[e]
    return sm.add_constant(pd.DataFrame(c))
def boot(fn, df, n):
    return np.array([fn(df.iloc[rng.integers(0, len(df), len(df))]) for _ in range(n)])
rows = []
non = q[~q.lsp_dom.astype(bool)]
ca = lambda z: sm.OLS(z.ls, X(z)).fit().params['mh']
c = ca(non); b = boot(ca, non, 1000); rows.append(('P16a non-LSP', len(non), c, b.std(), c / b.std()))
for nm, sub in [('ref P16a LSP stars', q[q.lsp_dom.astype(bool)]), ('ref P16a all', q)]:
    c = ca(sub); b = boot(ca, sub, 300); rows.append((nm, len(sub), c, b.std(), c / b.std()))
lg = lambda z, e=(): sm.Logit(z.lsp_dom.astype(float), X(z, e)).fit(disp=0).params
b0 = lg(q); b1 = lg(q, ('ls',))
bb = boot(lambda z: lg(z)['mh'], q, 300); bm = boot(lambda z: (lambda p: (p['mh'], p['ls']))(lg(z, ('ls',))), q, 300)
rows += [('P16b base beta', len(q), b0['mh'], bb.std(), b0['mh'] / bb.std()),
         ('P16b beta +ls', len(q), b1['mh'], bm[:, 0].std(), b1['mh'] / bm[:, 0].std()),
         ('P16b ls coef', len(q), b1['ls'], bm[:, 1].std(), b1['ls'] / bm[:, 1].std()),
         ('P16b reduction', len(q), 1 - b1['mh'] / b0['mh'], np.nan, np.nan)]
r = pd.DataFrame(rows, columns=['test', 'n', 'value', 'sigma', 'z'])
r.to_csv('results/stage5_mechanism/p16_rvjitter.csv', index=False); print(r.to_string())
print('median sigma_res km/s non-LSP:', 10**non.ls.median())
