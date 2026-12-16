"""P24: is the 'large-amplitude LSP stars read metal-poor' pattern a measurement bias or real? (prereg docs/stage5_mechanism_prereg.md)"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
g = pd.read_parquet('/mnt/project-files/stage3_agb/stage3_stars.parquet')
g = g[~g.mc & ~g.bulge & ~g.ell.astype(bool)].copy()
g['bprp'] = g.phot_bp_mean_mag - g.phot_rp_mean_mag; g['kw3'] = g.k_m_2mass - g.w3mpro
ok = g.kw3.notna() & g.bprp.notna() & (g.wise_sep < 3)
ref = g[ok & ~g.lsp_dom]; c = np.polyfit(ref.bprp, ref.kw3, 1)
g['E'] = g.kw3 - np.polyval(c, g.bprp); g.loc[~ok, 'E'] = np.nan
rows = []
def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b
    return b, np.sqrt(np.diag(r.var() * np.linalg.inv(X.T @ X)))
def lum(m): m = m + 3; return [m, m ** 2, m ** 3]

# ---- Gaia / XGBoost sample
G = g[(g.M_RP > -3.8) & (g.M_RP < -2) & (g.mh_xgboost > -1) & (g.parallax_over_error > 5)].copy()
G['A'] = np.where(G.lsp_dom, G.amp_lsp.fillna(G.a_dom), np.nan)
# S1 control: non-LSP, pulsation amplitude
N = G[~G.lsp_dom & (G.p_dom < 150) & (G.a_dom < 0.4) & (G.a_dom > 0)]
b, s = ols(N.mh_xgboost.values, np.column_stack([np.ones(len(N))] + lum(N.M_RP.values) + [np.log10(N.a_dom.values)]))
rows.append(dict(test='S1 XGB non-LSP d[M/H]/dlog A_puls', n=len(N), val=b[4], se=s[4]))
L = G[G.lsp_dom & (G.A > 0)]
b, s = ols(L.mh_xgboost.values, np.column_stack([np.ones(len(L))] + lum(L.M_RP.values) + [np.log10(L.A.values)]))
rows.append(dict(test='S1 XGB LSP d[M/H]/dlog A_LSP', n=len(L), val=b[4], se=s[4]))
med = L.A.median()
def beta_split(D, met, tag, lumcol):
    for name, keep in [('small', ~D.lsp_dom | (D.A < med)), ('large', ~D.lsp_dom | (D.A >= med))]:
        x = D[keep & D[met].notna()]; m = x[lumcol].values + (3 if lumcol == 'M_RP' else 6)
        X = np.column_stack([np.ones(len(x)), m, m ** 2, m ** 3, x[met].values])
        bb, C = A.logit_fit(X, x.lsp_dom); rows.append(dict(test=f'{tag} beta {name}-amp LSP', n=len(x), val=bb[4], se=np.sqrt(C[4, 4])))
beta_split(G, 'mh_xgboost', 'XGB all', 'M_RP')
beta_split(G[G.E < 0.1], 'mh_xgboost', 'S2 XGB dust-poor E<0.1', 'M_RP')
# ---- APOGEE sample with dust index
s4 = pd.read_parquet('/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet')
s4 = s4.merge(g[['source_id', 'E']], on='source_id', how='left')
ap = A.base(s4); ap = ap[(ap.parallax_over_error > 5) & (ap.MKs_plx < -4.5) & (ap.FE_H > -1)].copy()
ap['A'] = np.where(ap.lsp_dom, ap.amp_lsp, np.nan)
beta_split(ap, 'FE_H', 'APOGEE all', 'MKs_plx')
apd = ap[ap.E < 0.1]; beta_split(apd, 'FE_H', 'S2 APOGEE dust-poor E<0.1', 'MKs_plx')
rows.append(dict(test='APOGEE with E available', n=int(ap.E.notna().sum()), val=np.nan, se=np.nan))
# S1 in APOGEE
Na = ap[~ap.lsp_dom & (ap.p_dom < 150) & (ap.a_dom < 0.4) & (ap.a_dom > 0)]
mm = Na.MKs_plx.values + 6
b, s = ols(Na.FE_H.values, np.column_stack([np.ones(len(Na)), mm, mm ** 2, mm ** 3, np.log10(Na.a_dom.values)]))
rows.append(dict(test='S1 APOGEE non-LSP dFe/dlog A_puls', n=len(Na), val=b[4], se=s[4]))
# S3 two metallicities on the same LSP stars
La = ap[ap.lsp_dom & (ap.A > 0) & ap.mh_xgboost.notna()]; mm = La.MKs_plx.values + 6
X = np.column_stack([np.ones(len(La)), mm, mm ** 2, mm ** 3, np.log10(La.A.values)])
for met in ['FE_H', 'mh_xgboost']:
    b, s = ols(La[met].values, X); rows.append(dict(test=f'S3 {met} on APOGEE LSP stars d/dlog A', n=len(La), val=b[4], se=s[4]))
r = pd.DataFrame(rows); r['z'] = r.val / r.se; pd.set_option('display.width', 200)
print(r.round(3).to_string()); print('median A_LSP Gaia', med)
r.to_csv('results/stage5_mechanism/p24_bias.csv', index=False)
