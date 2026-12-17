"""P25 part D2 (addendum 2): extended globular-cluster sample = part D stars + single-independent-frequency members whose
period is 150-1000 d and that pass the project's standard LSP criterion (lsp_dom, Trabucchi+2023 Eq. 10)."""
import sys, numpy as np, pandas as pd, statsmodels.formula.api as smf
sys.path.insert(0, '.')
from lspml.tap import run
g = pd.read_csv('results/stage2_massloss/gc_lpv_members.csv')
g = g[g.member.astype(bool) & (g.M_RP < -2) & (g.model_phot_num_frequencies >= 2)]
ids = ','.join(str(i) for i in g.source_id)
t = run(f"""SELECT l.source_id, l.model_phot_frequency, l.model_g_amplitude, l.model_g_qr5_residuals, s.num_selected_g_fov
FROM gaiadr4.vari_long_period_variable l JOIN gaiadr4.vari_summary s ON s.source_id=l.source_id
WHERE l.source_id IN ({ids})""", sync=True).to_pandas()
t.columns = [c.lower() for c in t.columns]
lspdom = dict(zip(g.source_id, g.lsp_dom.astype(bool)))
rows = []
for r in t.itertuples():
    f = np.asarray(r.model_phot_frequency, float); a = np.asarray(r.model_g_amplitude, float)
    P = 1 / f[0::2]; Ai = a[0::2]
    if len(P) >= 2:
        cand = [k for k in range(len(P)) if 150 <= P[k] <= 1000 and P[k] >= 5 * np.min(np.delete(P, k))]
        src = 'part D'
    else:
        cand = [0] if (150 <= P[0] <= 1000 and lspdom[r.source_id]) else []
        src = 'single-period (new)'
    if not cand: continue
    k = max(cand, key=lambda j: Ai[j])
    rows.append(dict(source_id=r.source_id, src=src, P_lsp=P[k], A1=a[2 * k], A2=a[2 * k + 1],
                     sig=r.model_g_qr5_residuals / 3.29 * np.sqrt(2 / r.num_selected_g_fov)))
L = pd.DataFrame(rows).merge(g[['source_id', 'cluster', 'feh', 'M_RP', 'chemical_type']], on='source_id')
L['Rd'] = np.sqrt(np.clip(L.A2 ** 2 - L.sig ** 2, 0, None)) / L.A1; L['snr'] = L.A1 / L.sig
L = L[(L.snr >= 5) & (L.chemical_type != 'C')]
L['lA'], L['ls'], L['lP'] = np.log10(L.A1), np.log10(L.snr), np.log10(L.P_lsp)
L.to_csv('results/stage6_harmonic/gc_ext_stars.csv', index=False)
F = 'Rd ~ feh + lA + ls + M_RP + lP'
rng = np.random.default_rng(42); out = []
for lab, d in [('D2 all (judged)', L), ('part D stars only', L[L.src == 'part D']), ('new single-period stars only', L[L.src != 'part D'])]:
    b0 = smf.ols(F, d).fit().params.feh; cl = d.cluster.unique(); bs = []
    for _ in range(2000):
        x = pd.concat([d[d.cluster == c] for c in rng.choice(cl, len(cl))]); bs.append(smf.ols(F, x).fit().params.feh)
    se = np.std(bs)
    out.append(dict(sample=lab, n=len(d), n_cl=len(cl), b=b0, se=se, z=b0 / se, b_nocov=smf.ols('Rd ~ feh', d).fit().params.feh,
                    b_1cluster1vote=np.nan))
R = pd.DataFrame(out); b, se = R.b[0], R.se[0]
R['verdict'] = ['SUPPORT' if (b <= 0 and b / se <= -2) else ('CONTRADICTS FIELD' if b - 2 * se > -0.074 else 'GREY')] + ['(reference)'] * 2
print(R.round(4).to_string())
print(L.groupby(pd.cut(L.feh, [-2.5, -1.8, -1.4, -1.0, 0]), observed=True).agg(n=('Rd', 'size'), Rd=('Rd', 'median'), A1=('A1', 'median')).round(3))
R.to_csv('results/stage6_harmonic/gc_ext_fit.csv', index=False)
