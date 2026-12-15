"""P11: 対流の勢い型（docs/stage5_mechanism_prereg.md）。位置の余分なノイズを対流の激しさの代理に。"""
import numpy as np, pandas as pd, statsmodels.api as sm
rng = np.random.default_rng(11)
s = pd.read_parquet('/mnt/project-files/stage3_agb/stage3_stars.parquet')
a = pd.read_csv('/mnt/project-files/anomaly-data/lpv_scored.csv.gz',
                usecols=['source_id', 'f_log_aen', 'f_abbe_G', 'bp_rp'])
d = s.merge(a, on='source_id')
q = d[(d.M_RP > -3.8) & (d.M_RP < -2) & ~d.mc.astype(bool) & ~d.bulge.astype(bool) & ~d.ell.astype(bool)
      & d.mh_xgboost.notna() & (d.parallax_over_error > 10) & (d.dist_pc < 4000) & (d.a_dom < 0.4)
      & np.isfinite(d.f_log_aen)].copy()
aen = 10**q.f_log_aen - 1e-3
aen = np.where(aen <= 0, 1e-3, aen)
q['y'] = np.log10(aen * q.dist_pc / 1000.)
q['ld'] = np.log10(q.dist_pc)
q['abbe'] = q.f_abbe_G
print('N =', len(q), ' LSP frac =', q.lsp_dom.mean().round(3))

def X(df, extra=()):
    m = df.M_RP - (-2.9); g = df.phot_g_mean_mag - 11
    cols = {'mh': df.mh_xgboost, 'm1': m, 'm2': m**2, 'm3': m**3, 'g1': g, 'g2': g**2, 'g3': g**3, 'ld': df.ld}
    for e in extra: cols[e] = df[e]
    return sm.add_constant(pd.DataFrame(cols))

def boot(fn, df, n=1000):
    vals = [fn(df.iloc[rng.integers(0, len(df), len(df))]) for _ in range(n)]
    return np.array(vals)

rows = []
def ols_cz(df, ycol='y', extra=()):
    return sm.OLS(df[ycol], X(df, extra)).fit().params['mh']
def logit_b(df, extra=()):
    return sm.Logit(df.lsp_dom.astype(float), X(df, extra)).fit(disp=0).params

# P11a
for name, sub, ycol, extra in [('P11a main', q, 'y', ()),
                               ('P11a +colour', q, 'y', ('bp_rp',)),
                               ('P11a ruwe<1.4', q[q.ruwe < 1.4], 'y', ()),
                               ('ref abbe', q, 'abbe', ())]:
    c = ols_cz(sub, ycol, extra); b = boot(lambda z: ols_cz(z, ycol, extra), sub, 500 if name != 'P11a main' else 1000)
    rows.append((name, len(sub), c, b.std(), c / b.std())); print(rows[-1])

# P11b
q['y2'] = (q.y - q.y.mean())**2
base = logit_b(q); med = logit_b(q, ('y', 'y2'))
bb = boot(lambda z: logit_b(z)['mh'], q, 300)
bm = boot(lambda z: (lambda p: (p['mh'], p['y']))(logit_b(z.assign(y2=(z.y - z.y.mean())**2), ('y', 'y2'))), q, 300)
red = 1 - med['mh'] / base['mh']
print('P11b base beta', base['mh'], '+-', bb.std(), ' with y:', med['mh'], '+-', bm[:, 0].std(),
      ' reduction', red, ' y coef', med['y'], '+-', bm[:, 1].std())
rows.append(('P11b base beta', len(q), base['mh'], bb.std(), base['mh'] / bb.std()))
rows.append(('P11b beta with y,y2', len(q), med['mh'], bm[:, 0].std(), med['mh'] / bm[:, 0].std()))
rows.append(('P11b y coef', len(q), med['y'], bm[:, 1].std(), med['y'] / bm[:, 1].std()))
rows.append(('P11b reduction frac', len(q), red, np.nan, np.nan))
# 参考: abbe での仲介
ma = logit_b(q, ('abbe',)); rows.append(('ref beta with abbe', len(q), ma['mh'], np.nan, np.nan)); rows.append(('ref abbe coef', len(q), ma['abbe'], np.nan, np.nan))
pd.DataFrame(rows, columns=['test', 'n', 'value', 'sigma', 'z']).to_csv(
    '/home/user/lsp-massloss/results/stage5_mechanism/p11_convection.csv', index=False)
print(pd.DataFrame(rows, columns=['test', 'n', 'value', 'sigma', 'z']).to_string())
