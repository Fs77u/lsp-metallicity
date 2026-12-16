"""P25 part B robustness (post hoc, not part of the preregistered verdict):
(1) pulsation amplitude and residual scatter as extra covariates (red noise / irregularity could both add 2f power and
    bias XGBoost [M/H] low); (2) split by LSP amplitude (MC showed the SMC excess only at small A1);
(3) XGBoost on exactly the GSP-Spec-strict / APOGEE subsets; (4) without the noise debias (raw R)."""
import numpy as np, pandas as pd, statsmodels.formula.api as smf
b = pd.read_csv('results/stage6_harmonic/gaia_stars.csv')
a = pd.read_parquet('/mnt/project-files/anomaly-data/lpv_rv.parquet', columns=['SOURCE_ID', 'model_phot_frequency', 'model_g_amplitude', 'model_g_qr5_residuals']).rename(columns={'SOURCE_ID': 'source_id'})
def apul(r):
    f = np.array(r.model_phot_frequency.strip('[]').split(), float)[0::2]; g = np.array(r.model_g_amplitude.strip('[]').split(), float)[0::2]
    return g[np.argmax(f)]
a = a[a.source_id.isin(b.source_id)]
a['A_puls'] = [apul(r) for r in a.itertuples()]
b = b.merge(a[['source_id', 'A_puls', 'model_g_qr5_residuals']], on='source_id')
b['lApul'] = np.log10(b.A_puls); b['lq'] = np.log10(b.model_g_qr5_residuals)
m = b[(b.M_RP > -3.8) & (b.M_RP < -2)]
C = ' + lA + ls + M_RP + lP + bprp + E'
out = []
def f(d, met, lab, extra=C, y='Rd'):
    d = d.dropna(subset=[met, 'E', y]); o = smf.ols(f'{y} ~ {met}' + extra, d).fit(cov_type='HC3')
    out.append(dict(check=lab, met=met, n=len(d), b=o.params[met], se=o.bse[met]))
f(m, 'mh_xgboost', 'primary (repeat)')
f(m, 'mh_xgboost', '+ log A_puls + log qr5', C + ' + lApul + lq')
f(m, 'mh_xgboost', 'raw R (no debias)', y='R')
q = m.A1.quantile([0, 1 / 3, 2 / 3, 1]).to_numpy()
for i in range(3):
    f(m[(m.A1 >= q[i]) & (m.A1 <= q[i + 1])], 'mh_xgboost', f'LSP amplitude tercile {i + 1} ({q[i]:.3f}-{q[i + 1]:.3f} mag)')
f(m[m.snr >= 10], 'mh_xgboost', 'S/N>=10')
f(m[m.mh_gspspec_strict.notna()], 'mh_xgboost', 'XGBoost on GSP-Spec-strict subset')
f(m[m.mh_gspspec_strict.notna()], 'mh_gspspec_strict', 'GSP-Spec strict (repeat)')
ap = b[(b.M_RP < -2) & b.FE_H.notna()]
f(ap, 'mh_xgboost', 'XGBoost on APOGEE subset (M_RP<-2)'); f(ap, 'FE_H', 'APOGEE [Fe/H] (repeat)')
R = pd.DataFrame(out); R['z'] = R.b / R.se; print(R.round(4).to_string())
R.to_csv('results/stage6_harmonic/gaia_checks.csv', index=False)
