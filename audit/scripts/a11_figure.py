"""Audit summary figure -> audit/figures/audit_summary.png. Usage: python a11_figure.py (from audit/)"""
import json, pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
sc = pd.read_csv('results/indep_offset_scan.csv'); cl = json.load(open('results/indep_classification.json'))
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
a = ax[0]; a.fill_between(sc.delta, sc.beta - 2 * sc.se, sc.beta + 2 * sc.se, color='C0', alpha=.2)
a.plot(sc.delta, sc.beta, 'C0', label='constant shift'); a.plot(sc.delta, sc.beta_amp, 'C1--', label='shift ∝ LSP amplitude')
a.axhline(0, c='k', lw=.8); a.axvline(0.015, c='C0', ls=':'); a.axvline(0.040, c='C0', ls=':')
a.set_xlabel('assumed bias: LSP stars read low by δ [dex]'); a.set_ylabel('APOGEE β (±2σ band)'); a.legend(fontsize=8)
a.set_title('(a) β vs metallicity bias of LSP stars')
a = ax[1]; fs = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]
key = lambda f: 'paper: dominant period, Eq.10' if f == 1.0 else f'Eq.10 threshold x{f}'
for s, c, lab in [('apogee', 'C0', 'APOGEE (2,723)'), ('xp_wide', 'C2', 'Gaia XP (174,290)')]:
    b = [cl[s][key(f)]['beta'] for f in fs]; e = [cl[s][key(f)]['se'] for f in fs]
    a.errorbar(fs, b, yerr=2 * np.array(e), fmt='o-', c=c, label=lab, capsize=2)
a.axhline(0, c='k', lw=.8); a.set_xscale('log'); a.set_xticks(fs); a.set_xticklabels([str(f) for f in fs])
a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel('Eq.10 amplitude threshold × factor (1 = paper)'); a.set_ylabel('β (±2σ)'); a.legend(fontsize=8)
a.set_title('(b) β vs LSP classification line')
a = ax[2]; gc = pd.read_csv('results/gc_gc_models.csv').set_index('model')
rows = ['G1 reproduce main', 'G2 lsp_any', 'G4 A_dom<0.1', 'G5 A_dom<0.05', 'G7 [Fe/H]<-1 only', 'G8 [Fe/H]>-1 only',
        'G9 score>=2', 'G10 score>=1', 'G3 + log A_dom']
y = np.arange(len(rows))[::-1]
a.errorbar(gc.loc[rows, 'beta'], y, xerr=2 * gc.loc[rows, 'se_clboot'], fmt='o', c='C3', capsize=2)
a.set_yticks(y); a.set_yticklabels([r.split(' ', 1)[1] for r in rows], fontsize=8); a.axvline(0, c='k', lw=.8)
a.set_xlabel('β (±2σ, cluster bootstrap)'); a.set_title('(c) globular clusters (paper: −1.05±0.23)')
plt.tight_layout(); plt.savefig('figures/audit_summary.png', dpi=130)
