"""P25 part D: globular-cluster LPVs (spectroscopy-free [Fe/H]) -- LSP second-harmonic ratio vs cluster [Fe/H]."""
import sys, numpy as np, pandas as pd, statsmodels.formula.api as smf
sys.path.insert(0, '.')
from lspml.tap import run
g = pd.read_csv('results/stage2_massloss/gc_lpv_members.csv')
g = g[g.member.astype(bool) & (g.M_RP < -2) & (g.model_phot_num_frequencies >= 4)]
ids = ','.join(str(i) for i in g.source_id)
t = run(f"""SELECT l.source_id, l.model_phot_frequency, l.model_g_amplitude, l.model_g_qr5_residuals, s.num_selected_g_fov
FROM gaiadr4.vari_long_period_variable l JOIN gaiadr4.vari_summary s ON s.source_id=l.source_id
WHERE l.source_id IN ({ids})""", sync=True).to_pandas()
t.columns = [c.lower() for c in t.columns]
rows = []
for r in t.itertuples():
    f = np.asarray(r.model_phot_frequency, float); a = np.asarray(r.model_g_amplitude, float)
    P = 1 / f[0::2]; Ai = a[0::2]
    cand = [k for k in range(len(P)) if 150 <= P[k] <= 1000 and P[k] >= 5 * np.min(np.delete(P, k))]
    if not cand: continue
    k = max(cand, key=lambda j: Ai[j])
    rows.append(dict(source_id=r.source_id, P_lsp=P[k], A1=a[2 * k], A2=a[2 * k + 1],
                     sig=r.model_g_qr5_residuals / 3.29 * np.sqrt(2 / r.num_selected_g_fov)))
L = pd.DataFrame(rows).merge(g[['source_id', 'cluster', 'feh', 'M_RP', 'chemical_type']], on='source_id')
L['Rd'] = np.sqrt(np.clip(L.A2 ** 2 - L.sig ** 2, 0, None)) / L.A1; L['snr'] = L.A1 / L.sig
L = L[(L.snr >= 5) & (L.chemical_type != 'C')]
L['lA'], L['ls'], L['lP'] = np.log10(L.A1), np.log10(L.snr), np.log10(L.P_lsp)
L.to_csv('results/stage6_harmonic/gc_stars.csv', index=False)
F = 'Rd ~ feh + lA + ls + M_RP + lP'
b0 = smf.ols(F, L).fit().params.feh
rng = np.random.default_rng(4); cl = L.cluster.unique(); bs = []
for _ in range(2000):
    d = pd.concat([L[L.cluster == c] for c in rng.choice(cl, len(cl))]); bs.append(smf.ols(F, d).fit().params.feh)
se = np.std(bs); b1 = smf.ols('Rd ~ feh', L).fit().params.feh
v = 'SUPPORT' if (b0 <= 0 and b0 / se <= -2) else ('NOT SUPPORTED' if b0 >= 0 else 'INSUFFICIENT')
print(f'n={len(L)} stars, {L.cluster.nunique()} clusters; b={b0:.3f}+-{se:.3f} (z={b0/se:.2f}); no-covariate b={b1:.3f}; verdict {v}')
print(L.groupby(pd.cut(L.feh, [-2.5, -1.8, -1.4, -1.0, 0])).agg(n=('Rd', 'size'), Rd=('Rd', 'median'), A1=('A1', 'median')).round(3))
pd.DataFrame([dict(n=len(L), n_cl=L.cluster.nunique(), b=b0, se=se, b_nocov=b1, verdict=v)]).to_csv('results/stage6_harmonic/gc_fit.csv', index=False)
