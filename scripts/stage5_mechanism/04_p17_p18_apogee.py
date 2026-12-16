"""P17 マクロ乱流 / P18 H2潜熱。APOGEE標本（PR #19 と同条件）。"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
s = pd.read_parquet('/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet')
br = pd.read_parquet('/home/user/apogee/broad.parquet').sort_values('SNR', ascending=False).drop_duplicates(['APOGEE_ID', 'TELESCOPE'])
s = s.merge(br.drop(columns='SNR'), on=['APOGEE_ID', 'TELESCOPE'], how='left')
b = A.base(s); d = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)].copy()
m = d.MKs_plx + 6; d['m1'], d['m2'], d['m3'] = m, m**2, m**3
d['h'] = np.maximum(0, 3350 - d.TEFF) / 100
rows = []
def logit(dd, covs, name):
    X = np.column_stack([np.ones(len(dd))] + [dd[c].to_numpy(float) for c in ['m1', 'm2', 'm3'] + covs])
    bb, C = A.logit_fit(X, dd.lsp_dom); r = {'model': name, 'n': len(dd)}
    for i, c in enumerate(covs): r[c] = bb[4 + i]; r[c + '_se'] = np.sqrt(C[4 + i, 4 + i])
    rows.append(r); print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}); return r
dv = d.dropna(subset=['VMACRO'])
import statsmodels.api as sm
X = sm.add_constant(dv[['FE_H', 'm1', 'm2', 'm3']]); o = sm.OLS(dv.VMACRO, X).fit()
rows.append({'model': 'P17a OLS VMACRO', 'n': len(dv), 'FE_H': o.params.FE_H, 'FE_H_se': o.bse.FE_H}); print(rows[-1])
logit(dv, ['FE_H'], 'P17b base'); logit(dv, ['FE_H', 'VMACRO'], 'P17b +VMACRO')
logit(d, ['FE_H'], 'P18 base'); logit(d, ['FE_H', 'h'], 'P18 +h')
for lo, hi in [(3200, 3350), (3350, 3500), (3500, 3700), (3700, 4500)]:
    q = d[d.TEFF.between(lo, hi)]; print(f'Teff {lo}-{hi}: n={len(q)} LSP frac={q.lsp_dom.mean():.3f} mean FE_H={q.FE_H.mean():.2f}')
pd.DataFrame(rows).to_csv('results/stage5_mechanism/p17_p18_apogee.csv', index=False)
