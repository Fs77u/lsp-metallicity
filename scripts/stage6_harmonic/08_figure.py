"""P25 summary figure: results/stage6_harmonic/fig_harmonic.png"""
import pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, statsmodels.formula.api as smf
R = pathlib.Path('results/stage6_harmonic')
bul = (R / 'bulge_stars.csv').exists()
fig, ax = plt.subplots(1, 4 if bul else 3, figsize=(17 if bul else 13, 4.2))
# (a) MC
mc = pd.read_csv(R / 'mc_complete.csv'); rb = pd.read_csv(R / 'mc_robust.csv')
lab = ['P23 cut\n(cat. A>=0.04)', 'complete\nA1>=0.012', 'complete\nA1>=0.025', 'complete\nA1 0.012-0.025']
val = [rb.delta[1], *mc[mc.model == 'Rd ~ smc + M_I + lP + ls'].smc_minus_lmc.iloc[1:].to_numpy()[[0, 2, 3]]]
err = [rb.se[1], *mc[mc.model == 'Rd ~ smc + M_I + lP + ls'].se.iloc[1:].to_numpy()[[0, 2, 3]]]
ax[0].bar(range(4), val, yerr=np.array(err) * 1.0, color=['#bbbbbb', '#3b6ea5', '#3b6ea5', '#3b6ea5'], capsize=4)
ax[0].axhline(0, color='k', lw=.8); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(lab, fontsize=8)
ax[0].set_ylabel('SMC − LMC  in  A2/A1 (debiased)'); ax[0].set_title('(a) Magellanic Clouds, OGLE-III I', fontsize=10)


def partial(ax_, d, met, F, bins, title, xl, color):
    m = smf.ols(F, d).fit(); b = m.params[met]
    y = m.resid + b * d[met]; y = y - np.median(y) + np.median(d.Rd)
    g = pd.DataFrame({'x': d[met], 'y': y}).groupby(pd.cut(d[met], bins), observed=True)
    s = g.agg(x=('x', 'median'), y=('y', 'median'), n=('y', 'size'), sd=('y', 'std'))
    ax_.errorbar(s.x, s.y, yerr=1.2533 * s.sd / np.sqrt(s.n), fmt='o', color=color, capsize=3)
    xx = np.linspace(s.x.min(), s.x.max(), 10); ax_.plot(xx, np.median(d.Rd) + b * (xx - np.median(d[met])), color=color, alpha=.6)
    ax_.set_xlabel(xl); ax_.set_ylabel('A2/A1 at fixed amplitude, S/N, L, P'); ax_.set_title(title, fontsize=10)


g = pd.read_csv(R / 'gaia_stars.csv'); g = g[(g.M_RP > -3.8) & (g.M_RP < -2)].dropna(subset=['mh_xgboost', 'E'])
gf = pd.read_csv(R / 'gaia_fits.csv').iloc[0]
partial(ax[1], g, 'mh_xgboost', 'Rd ~ mh_xgboost + lA + ls + M_RP + lP + bprp + E', [-2.5, -1, -0.7, -0.5, -0.35, -0.2, 0, 0.6],
        f'(b) Milky Way, Gaia DR4 G  (n={len(g)})\nslope {gf.b:+.3f}±{gf.se:.3f} /dex (preregistered: {gf.verdict_primary})', '[M/H] (XGBoost)', '#c0392b')
c = pd.read_csv(R / 'gc_ext_stars.csv').dropna(subset=['feh']); cf = pd.read_csv(R / 'gc_ext_fit.csv').iloc[0]
partial(ax[2], c, 'feh', 'Rd ~ feh + lA + ls + M_RP + lP', [-2.5, -1.8, -1.4, -1.0, 0],
        f'(c) Globular clusters, Gaia DR4  (n={len(c)}, {cf.n_cl} GCs)\nslope {cf.b:+.3f}±{cf.se:.3f} /dex', 'cluster [Fe/H]', '#7d3c98')
if bul:
    b = pd.read_csv(R / 'bulge_stars.csv'); b = b[b.A1 >= 0.012].dropna(subset=['VI'])
    bf = pd.read_csv(R / 'bulge_fits.csv').iloc[2]
    partial(ax[3], b, 'mh', 'Rd ~ mh + lA + ls + M_K + lP + VI + A_K', list(np.quantile(b.mh, np.linspace(0, 1, 7))),
            f'(d) Bulge, OGLE-III I (complete, n={len(b)})\nslope {bf.b:+.3f}±{bf.se:.3f} /dex', '[M/H] (XGBoost)', '#16a085')
plt.tight_layout(); plt.savefig(R / 'fig_harmonic.png', dpi=130); print('ok')
