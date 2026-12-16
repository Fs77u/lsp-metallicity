"""Exploratory (Gemini web R2 rebuttal 3): is the APOGEE [Fe/H] offset of LSP stars a variability-induced spectroscopic bias?
If so it should scale with LSP amplitude: beta from small-amplitude LSP stars only should be ~0. Restricted to [Fe/H] > -1."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts/stage5_mechanism'); import _apogee_lib as A
s = pd.read_parquet('/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet')
b = A.base(s); d = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5) & (b.FE_H > -1)].copy()
m = d.MKs_plx + 6; d['m1'], d['m2'], d['m3'] = m, m**2, m**3
med = d.loc[d.lsp_dom, 'amp_lsp'].median(); rows = []
for name, keep in [('all', np.ones(len(d), bool)), ('small-amp LSP only', ~d.lsp_dom | (d.amp_lsp < med)),
                   ('large-amp LSP only', ~d.lsp_dom | (d.amp_lsp >= med))]:
    x = d[keep]; X = np.column_stack([np.ones(len(x)), x.m1, x.m2, x.m3, x.FE_H])
    bb, C = A.logit_fit(X, x.lsp_dom); rows.append(dict(sample=name, n=len(x), n_lsp=int(x.lsp_dom.sum()), beta=bb[4], se=np.sqrt(C[4, 4])))
L = d[d.lsp_dom]; X = np.column_stack([np.ones(len(L)), L.m1, L.m2, L.m3, np.log10(L.amp_lsp)])
c, *_ = np.linalg.lstsq(X, L.FE_H, rcond=None); res = L.FE_H - X @ c; se = np.sqrt(res.var() * np.linalg.inv(X.T @ X)[4, 4])
rows.append(dict(sample='LSP stars: dFe/dlogA', n=len(L), beta=c[4], se=se))
r = pd.DataFrame(rows); r['amp_median'] = med; print(r.round(3)); r.to_csv('results/stage5_mechanism/apogee_ampsplit.csv', index=False)
