"""P25 part A follow-up (post hoc): the OGLE catalogue LSP amplitude includes harmonic power, so the P21/P23 cut
(catalogue A >= 0.04 mag) preferentially keeps small-A1 stars with large A2/A1, and the quieter SMC has more stars
near the cut. Here the sample is extended to catalogue A >= 0.02 (02_fetch_lowamp.py), the LMC sampling fraction is
equalised (70%), and SMC vs LMC is compared in samples selected on the fitted sinusoidal A1 that are complete.
Writes results/stage6_harmonic/mc_complete.csv"""
import numpy as np, pandas as pd, pathlib, statsmodels.formula.api as smf
D = pathlib.Path.home() / 'ogle3'
src = open('scripts/stage6_harmonic/01_mc_robust.py').read().split('rows = []')[0]
exec(src.replace("sel = pd.read_csv(D / 'p21_sel.csv')", "sel = None"))
lo = pd.read_csv(D / 'p25_lowamp_sel.csv')
lo = pd.concat([lo[lo.gal == 'smc'], lo[lo.gal == 'lmc'].sample(frac=2500 / 3570, random_state=1)])
rows = []
for r in lo.itertuples():
    t, x = load(r.id)
    if len(t) < 50: continue
    f, *_ = fit(t, x, r.P1, [r.P_s]); rows.append(dict(id=r.id, gal=r.gal, M_I=r.M_I, P=r.P1, Acat=r.A1, **f))
n = pd.DataFrame(rows)
n['R'] = n.A2 / n.A1; n['Rd'] = np.sqrt(np.clip(n.A2 ** 2 - n.sA2 ** 2, 0, None)) / n.A1; n['snr'] = n.A1 / n.sA1
o = pd.read_csv('results/stage6_harmonic/mc_stars.csv').merge(pd.read_csv(D / 'p21_sel.csv')[['id', 'A1']].rename(columns={'A1': 'Acat'}), on='id')
o = pd.concat([o, n], ignore_index=True)
o['smc'] = (o.gal == 'smc').astype(int); o['lA'] = np.log10(o.A1); o['lP'] = np.log10(o.P); o['ls'] = np.log10(o.snr)
out = []
for lab, c in [('P23 cut: catalogue A>=0.04 (incomplete in A1)', o.Acat >= 0.04),
               ('complete: fitted A1>=0.012', o.A1 >= 0.012), ('complete: fitted A1>=0.018', o.A1 >= 0.018),
               ('complete: fitted A1>=0.025', o.A1 >= 0.025), ('complete: 0.012<=A1<0.025', (o.A1 >= 0.012) & (o.A1 < 0.025))]:
    b = o[c]
    for f in ['Rd ~ smc + M_I + lP + ls', 'Rd ~ smc + M_I + lP + ls + lA']:
        m = smf.quantreg(f, b).fit(q=0.5)
        out.append(dict(sample=lab, model=f, n_smc=int(b.smc.sum()), n_lmc=int((1 - b.smc).sum()),
                        med_smc=b.Rd[b.smc == 1].median(), med_lmc=b.Rd[b.smc == 0].median(),
                        smc_minus_lmc=m.params.smc, se=m.bse.smc))
R = pd.DataFrame(out); R['z'] = R.smc_minus_lmc / R.se
print(R.round(3).to_string()); R.to_csv('results/stage6_harmonic/mc_complete.csv', index=False)
o.to_csv('results/stage6_harmonic/mc_stars_all.csv', index=False)
