from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[2]; R = pd.read_csv(ROOT / 'audit/bulge_band/results/bulge_band.csv')
d = pd.read_parquet(ROOT / 'data/bb_analysis.parquet')
S = d[d.same & (d.type != 'Mira') & d.MK.between(-8, -5) & (d.A_I > 0) & (d.A_G > 0)]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
pick = [('S3a', 'OGLE setup\n(dK band)'), ('POSTHOC DR4 LSP A_G, 0<=dK<1, dK', 'Gaia G,\ndK band'), ('S3b', 'OGLE I,\nfixed M_K'),
        ('S3e2', 'Gaia setup\n(G, fixed M_K)'), ('S3h', 'same LSP, I\ndK'), ('S3i', 'same LSP, G\ndK'), ('S3j', 'same LSP, I\nM_K'), ('S3k', 'same LSP, G\nM_K')]
for i, (k, lab) in enumerate(pick):
    r = R[R.test.str.startswith(k)].iloc[0]; v, e = r.val, r.se
    if 'mh~logA' in r.test: v, e = np.nan, np.nan
    col = '#c0392b' if ('dK' in lab) else '#2471a3'
    ax[0].errorbar(i, v, 2 * e, fmt='o', color=col, capsize=3)
ax[0].axhline(0, color='k', lw=.8); ax[0].set_xticks(range(len(pick))); ax[0].set_xticklabels([p[1] for p in pick], fontsize=6.5, rotation=30)
ax[0].set_ylabel('d log A_LSP / d[M/H]  (±2σ)'); ax[0].set_title('Sign follows the luminosity control (red: dK, blue: M_K)')
sc = ax[1].scatter(np.log10(S.A_I), np.log10(S.A_G), c=S.mh, s=6, cmap='coolwarm', vmin=-0.8, vmax=0.4)
x = np.linspace(-2.2, 0, 2); ax[1].plot(x, x + np.log10(np.median(S.A_G / S.A_I)), 'k--', lw=.8)
ax[1].set_xlabel('log A_I (OGLE)'); ax[1].set_ylabel('log A_G (DR4)'); ax[1].set_title(f'Same LSP in both catalogues (N={len(S)})'); plt.colorbar(sc, ax=ax[1], label='XP [M/H]')
S = S.assign(r=np.log10(S.A_G / S.A_I)); b = pd.qcut(S.mh, 6); g = S.groupby(b, observed=True)
ax[2].errorbar(g.mh.median(), g.r.median(), 1.25 * g.r.std() / np.sqrt(g.r.size()), fmt='o-', label='all')
bins = pd.qcut(S.bprp, 3, labels=['bluer', 'mid', 'redder'])
for nm, gg in S.groupby(bins, observed=True):
    h = gg.groupby(pd.qcut(gg.mh, 4), observed=True); ax[2].plot(h.mh.median(), h.r.median(), '.--', label=f'BP-RP {nm}', alpha=.7)
ax[2].set_xlabel('XP [M/H]'); ax[2].set_ylabel('log(A_G / A_I)'); ax[2].legend(fontsize=7); ax[2].set_title('Band ratio vs metallicity')
plt.tight_layout(); plt.savefig(ROOT / 'audit/bulge_band/fig_bulge_band.png', dpi=130)
