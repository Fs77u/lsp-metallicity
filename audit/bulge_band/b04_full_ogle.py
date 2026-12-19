"""S0/S3 on the full OGLE bulge sample (original stage3_bulge prepare()): original dK-band control vs M_K controls.
Needs data/bulge_lpv_xgb.parquet + data/bulge_lpv_ir.parquet (scripts/stage3_bulge/01, 02)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
ns = {'__file__': str(ROOT / 'scripts/stage3_bulge/03_bulge_lsp.py')}
exec(open(ROOT / 'scripts/stage3_bulge/03_bulge_lsp.py').read().split('def main')[0], ns)
d = ns['prepare']()
rows = []
def ols(y, X, tag):
    X = np.column_stack([np.ones(len(y))] + X); b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b
    XtXi = np.linalg.inv(X.T @ X); S = (X * r[:, None]).T @ (X * r[:, None]) * len(y) / (len(y) - X.shape[1])
    se = np.sqrt(np.diag(XtXi @ S @ XtXi)); rows.append(dict(test=tag, n=len(y), val=b[1], se=se[1], z=b[1] / se[1], c_lum=b[2])); return b
for col, nm in [('a_lsp', 'LSP'), ('a_pul', 'pulsation')]:
    q = d[np.isfinite(d[col]) & (d[col] > 0)]
    s = q[(q.dK >= 0) & (q.dK < 1)]; y = np.log10(s[col].to_numpy())
    ols(y, [s.mh.values, s.dK.values, s.A_K.values], f'{nm}: original (0<=dK<1, logA ~ mh + dK + A_K)')
    ols(y, [s.mh.values, s.M_K.values, s.A_K.values], f'{nm}: same stars, logA ~ mh + M_K + A_K')
    s2 = q[q.M_K.between(-8, -5)]; y2 = np.log10(s2[col].to_numpy())
    ols(y2, [s2.mh.values, s2.M_K.values, s2.A_K.values], f'{nm}: -8<M_K<-5, logA ~ mh + M_K + A_K (Gaia-style)')
    ols(s2.mh.values, [y2, s2.M_K.values, s2.A_K.values], f'{nm}: -8<M_K<-5, mh ~ logA + M_K + A_K (Gaia regression direction)')
    for lo, hi in [(0, 1), (0, 1.8), (1, 2)]:
        s3 = q[(q.dK >= lo) & (q.dK < hi)]; y3 = np.log10(s3[col].to_numpy())
        ols(y3, [s3.mh.values, s3.M_K.values, s3.A_K.values], f'{nm}: {lo}<=dK<{hi} band + M_K linear (field style)')
R = pd.DataFrame(rows); R.to_csv(ROOT / 'audit/bulge_band/results/full_ogle.csv', index=False)
pd.set_option('display.width', 250); print(len(d), 'OGLE bulge stars'); print(R.round(3).to_string())
