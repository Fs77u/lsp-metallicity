"""P24 follow-up (exploratory): worst case — treat the non-LSP slope d[M/H]/dlogA_puls entirely as a bias, remove it from
every star (LSP stars with their LSP amplitude, others with pulsation amplitude) and recompute the pillar beta."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
g = pd.read_parquet('/mnt/project-files/stage3_agb/stage3_stars.parquet')
g = g[~g.mc & ~g.bulge & ~g.ell.astype(bool)]
G = g[(g.M_RP > -3.8) & (g.M_RP < -2) & (g.mh_xgboost > -1) & (g.parallax_over_error > 5) & (g.a_dom > 0) & (g.a_dom < 0.4)].copy()
G['Ause'] = np.where(G.lsp_dom, G.amp_lsp.fillna(G.a_dom), G.a_dom); G = G[G.Ause > 0]
rows = []
for k in [0.0, -0.106, -0.149]:
    mh = G.mh_xgboost - k * np.log10(G.Ause / G.Ause.median())
    m = G.M_RP.values + 3; X = np.column_stack([np.ones(len(G)), m, m ** 2, m ** 3, mh])
    b, C = A.logit_fit(X, G.lsp_dom); rows.append(dict(bias_slope_removed=k, n=len(G), beta=b[4], se=np.sqrt(C[4, 4])))
r = pd.DataFrame(rows); print(r.round(3)); r.to_csv('results/stage5_mechanism/p24_worstcase.csv', index=False)
