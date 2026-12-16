"""P22 判定: 各 (M, logL, 設定) で最も成長の速い外層モードの eta の金属量依存 dln(eta)/dlnZ。"""
import sys, glob, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
d = pd.concat([pd.read_csv(f) for f in glob.glob(str(ROOT / 'results/stage5_tdc_cache/*.csv'))])
d = d.dropna(subset=['eta'])
top = d.sort_values('eta', ascending=False).groupby(['Z', 'M', 'logL', 'var']).head(1).copy()
top['om_over_eta'] = top.omega_r / top.eta
top['P_over_PF'] = top.period_days / top.P_F
rows = []
for (M, L, v), g in top.groupby(['M', 'logL', 'var']):
    if g.Z.nunique() < 3 or (g.eta <= 0).any(): continue
    s = np.polyfit(np.log(g.Z), np.log(g.eta), 1)[0]
    rows.append(dict(M=M, logL=L, var=v, dlneta_dlnZ=s, **{f'eta_Z{z}': g[g.Z == z].eta.iloc[0] for z in g.Z},
                     **{f'om/eta_Z{z}': g[g.Z == z].om_over_eta.iloc[0] for z in g.Z},
                     **{f'P/PF_Z{z}': g[g.Z == z].P_over_PF.iloc[0] for z in g.Z}))
r = pd.DataFrame(rows).sort_values(['var', 'M', 'logL'])
pd.set_option('display.width', 250); print(r.round(3).to_string())
print(r.groupby('var').dlneta_dlnZ.agg(['mean', 'min', 'max', 'size']).round(3))
top.to_csv(ROOT / 'results/stage5_tdc_top.csv', index=False); r.to_csv(ROOT / 'results/stage5_tdc_slopes.csv', index=False)
