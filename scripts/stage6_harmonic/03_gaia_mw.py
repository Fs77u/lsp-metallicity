"""P25 part B (primary test): Milky-Way Gaia DR4 LPVs -- is the LSP second-harmonic ratio R=A2/A1 larger at low [M/H]?
Inputs (project files): anomaly-data/lpv_rv.parquet (DR4 LPV multi-frequency G model, RV subset) x
stage3_agb/stage3_stars.parquet (XGBoost / GSP-Spec strict [M/H], M_RP, 2MASS/WISE), stage4_apogee (APOGEE [Fe/H]).
Definitions exactly as in docs/preregistration_p25_harmonic.md. Writes results/stage6_harmonic/gaia_stars.csv, gaia_fits.csv
"""
import numpy as np, pandas as pd, pathlib
import statsmodels.formula.api as smf
PF = pathlib.Path('/mnt/project-files')
OUT = pathlib.Path('results/stage6_harmonic'); OUT.mkdir(parents=True, exist_ok=True)


def arr(v):
    if isinstance(v, str): return np.array(v.strip('[]').split(), float)
    return np.atleast_1d(np.asarray(v, float))


a = pd.read_parquet(PF / 'anomaly-data/lpv_rv.parquet',
                    columns=['SOURCE_ID', 'chemical_type', 'model_phot_frequency', 'model_g_amplitude', 'model_g_phase',
                             'model_g_qr5_residuals', 'num_selected_g_fov', 'bp_rp']).rename(columns={'SOURCE_ID': 'source_id'})
rows = []
for r in a.itertuples():
    f, g, ph = arr(r.model_phot_frequency), arr(r.model_g_amplitude), arr(r.model_g_phase)
    if len(f) < 4: continue
    fi, Ai = f[0::2], g[0::2]; P = 1 / fi
    cand = [k for k in range(len(P)) if 150 <= P[k] <= 1000 and P[k] >= 5 * np.min(np.delete(P, k))]
    if not cand: continue
    k = max(cand, key=lambda j: Ai[j])
    rows.append(dict(source_id=r.source_id, P_lsp=P[k], A1=g[2 * k], A2=g[2 * k + 1],
                     dphi=((ph[2 * k + 1] - 2 * ph[2 * k] + np.pi) % (2 * np.pi) - np.pi) if len(ph) == len(g) else np.nan,
                     P_puls=np.min(np.delete(P, k)), chem=r.chemical_type,
                     sig=r.model_g_qr5_residuals / 3.29 * np.sqrt(2 / r.num_selected_g_fov)))
L = pd.DataFrame(rows)
s = pd.read_parquet(PF / 'stage3_agb/stage3_stars.parquet')
# dust: Ks-W3 relative to non-LSP stars in 0.2 mag BP-RP bins
s['bprp'] = s.phot_bp_mean_mag - s.phot_rp_mean_mag; s['kw3'] = s.k_m_2mass - s.w3mpro
s['cb'] = (s.bprp / 0.2).round()
ref = s[~s.lsp_any.astype(bool)].groupby('cb').kw3.median()
s['E'] = s.kw3 - s.cb.map(ref)
m = L.merge(s[['source_id', 'mh_xgboost', 'mh_gspspec_strict', 'M_RP', 'parallax_over_error', 'bprp', 'E', 'lsp_dom']],
            on='source_id')
ap = pd.read_parquet(PF / 'stage4_apogee/stage4_apogee_stars.parquet', columns=['source_id', 'FE_H'])
m = m.merge(ap.drop_duplicates('source_id'), on='source_id', how='left')
m['R'] = m.A2 / m.A1
m['Rd'] = np.sqrt(np.clip(m.A2 ** 2 - m.sig ** 2, 0, None)) / m.A1
m['snr'] = m.A1 / m.sig; m['lA'] = np.log10(m.A1); m['ls'] = np.log10(m.snr); m['lP'] = np.log10(m.P_lsp)
base = m[(m.chem != 'C') & (m.parallax_over_error > 5) & (m.snr >= 5)]
base.to_csv(OUT / 'gaia_stars.csv', index=False)
COV = ' + lA + ls + M_RP + lP + bprp + E'


def fit(df, met, label, extra=COV):
    d = df.dropna(subset=[met, 'E', 'Rd', 'M_RP'])
    o = smf.ols(f'Rd ~ {met}' + extra, d).fit(cov_type='HC3')
    q = smf.quantreg(f'Rd ~ {met}' + extra, d).fit(q=0.5)
    b, se = o.params[met], o.bse[met]
    return dict(sample=label, met=met, n=len(d), b=b, se=se, z=b / se, lo95=b - 1.96 * se, hi95=b + 1.96 * se,
                b_median_reg=q.params[met], se_median_reg=q.bse[met], Rd_median=d.Rd.median())


main = base[(base.M_RP > -3.8) & (base.M_RP < -2)]
res = [fit(main, 'mh_xgboost', 'PRIMARY main band -3.8<M_RP<-2'),
       fit(base[base.M_RP < -2], 'mh_xgboost', 'all M_RP<-2'),
       fit(main[main.E < 0.1], 'mh_xgboost', 'main, dust-poor E<0.1'),
       fit(main[main.E >= 0.1], 'mh_xgboost', 'main, dusty E>=0.1'),
       fit(main[main.chem == 'O'], 'mh_xgboost', 'main, chemical_type O only'),
       fit(main, 'mh_xgboost', 'main, no amplitude controls', extra=' + M_RP + lP + bprp + E'),
       fit(main, 'mh_gspspec_strict', 'check: GSP-Spec strict'),
       fit(base[base.M_RP < -2], 'FE_H', 'check: APOGEE [Fe/H], M_RP<-2')]
R = pd.DataFrame(res)
b, lo, hi = R.b[0], R.lo95[0], R.hi95[0]
verdict = 'PASS' if (b <= -0.04 and b / R.se[0] <= -3) else ('FAIL' if (b >= 0 or (hi > -0.02 and lo > -0.06)) else 'GREY')
print(R.round(4).to_string()); print('verdict (preregistered, primary):', verdict)
R['verdict_primary'] = verdict
R.to_csv(OUT / 'gaia_fits.csv', index=False)
# descriptive: median Rd by [M/H] bin, main band
main = main.assign(bm=pd.cut(main.mh_xgboost, [-2.5, -0.9, -0.6, -0.4, -0.2, 0, 0.6]))
print(main.groupby('bm', observed=True).agg(n=('Rd', 'size'), Rd=('Rd', 'median'), A1=('A1', 'median'), snr=('snr', 'median')).round(3))
