"""Referee 4 (a), post hoc (not pre-registered): the D2 emulation keeps too many faint LMC stars. Raise the detection floor by a
factor k until the pseudo-SMC's ratio (band stars)/(stars with M_RP < -3.8) matches the real SMC, then recompute OR_sim.
Writes audit/referee4/results/a_posthoc.csv"""
import importlib.util, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location('a', ROOT / 'audit/referee4/a_depth_smear.py'); a = importlib.util.module_from_spec(spec); spec.loader.exec_module(a)
df = a.mc.load(); df = df[df['n_obs'] > 0].reset_index(drop=True); P, A = a.g_periods_amplitudes(df)
L = (df.cloud == 'LMC').to_numpy(); S = ~L
fl = pd.read_csv(ROOT / 'audit/referee4/results/a_floor.csv'); glim = np.percentile(df.loc[S, 'G'], 99.5)
def ratio(d): return ((d.M_RP >= a.LO) & (d.M_RP < a.HI)).sum() / (d.M_RP < -3.8).sum()
print('count ratio band/above-tip: SMC', round(ratio(df[S]), 3), 'LMC', round(ratio(df[L]), 3))
rng = np.random.default_rng(45); dl = df[L].reset_index(drop=True); PL, AL = P[L], A[L]; rows = []
for k in [1, 1.5, 2, 3, 4, 6]:
    ff = lambda g: k * np.interp(g, fl.G, fl.floor)
    for sg in [0.3]:
        res = []
        for it in range(100):
            half = rng.random(len(dl)) < 0.5; x = dl[half].copy(); y = dl[~half].copy()
            sm = rng.normal(0, sg, len(x)); x['M_RP'] = x['M_RP'].to_numpy() + sm
            alive, dom = a.degrade(x, PL[half], AL[half], a.DDM + sm, ff, glim); x['lsp_dom'] = dom; x = x[alive]
            r = ratio(x); x = x[(x.M_RP >= a.LO) & (x.M_RP < a.HI)]; y = y[(y.M_RP >= a.LO) & (y.M_RP < a.HI)]
            lb, _ = a.fit(pd.concat([x, y]), np.r_[np.ones(len(x)), np.zeros(len(y))]); res.append((lb, r, len(x)))
        res = np.array(res); rows.append(dict(floor_factor=k, sigma=sg, OR=np.exp(res[:, 0].mean()), ln_or=res[:, 0].mean(),
                                              spread=res[:, 0].std(), count_ratio=res[:, 1].mean(), n_pseudo=res[:, 2].mean()))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(ROOT / 'audit/referee4/results/a_posthoc.csv', index=False)
