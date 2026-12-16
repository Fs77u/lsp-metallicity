"""Stage 4D summary figure: results/stage4_indep/fig_indep_summary.png"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "stage4_indep"
g = pd.read_csv(R / "gc_recheck.csv").set_index("model")
b = pd.read_csv(R / "gc_recheck_bins.csv")
gr = pd.read_csv(R / "gradient.csv").set_index("model")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
mid = [-2.15, -1.65, -1.35, -1.05, -0.6]
k = np.round(b.lsp * b.n)
p = (k + 1) / (b.n + 2)
e = np.sqrt(p * (1 - p) / b.n)
ax[0].errorbar(mid, b.lsp, yerr=e, fmt="o", color="#1f5fa8")
for x, y, n, c in zip(mid, b.lsp, b.n, b.ncl):
    ax[0].annotate(f"{n} stars / {c} GCs", (x, y), textcoords="offset points", xytext=(4, 6), fontsize=8)
ax[0].set_xlabel("cluster [Fe/H] (Harris 2010)")
ax[0].set_ylabel("LSP fraction (dominant period), M_RP < -2")
ax[0].set_title("Globular-cluster LPVs (score_lpv >= 3)")
rows = [("APOGEE, LPV's own spectrum (PR #19)", -0.36, 0.12, "#777777"),
        ("GC, all (cluster bootstrap)", g.loc["G main (score>=3, lsp_dom)", "beta"], g.loc["G main (score>=3, lsp_dom)", "se_boot"], "#1f5fa8"),
        ("GC, one cluster one vote", g.loc["G one cluster one vote (n>=2)", "beta"], g.loc["G one cluster one vote (n>=2)", "se_boot"], "#1f5fa8"),
        ("GC, [Fe/H] > -1.5", g.loc["G [Fe/H]>-1.5", "beta"], g.loc["G [Fe/H]>-1.5", "se_boot"], "#1f5fa8"),
        ("Disc gradient (OCCAM g), main", gr.loc["R main", "beta_R"], gr.loc["R main", "beta_R_se"], "#c2552b"),
        ("Disc gradient, |z|<0.2 kpc", gr.loc["R |z|<0.2", "beta_R"], gr.loc["R |z|<0.2", "beta_R_se"], "#c2552b")]
for i, (lab, v, s, c) in enumerate(rows[::-1]):
    ax[1].errorbar(v, i, xerr=s, fmt="o", color=c)
ax[1].set_yticks(range(len(rows)))
ax[1].set_yticklabels([r[0] for r in rows[::-1]], fontsize=8)
ax[1].axvline(0, color="k", lw=0.8)
ax[1].set_xlabel("beta = d logit P(LSP) / d[Fe/H]   (pillar: < 0)")
ax[1].set_title("Spectrum-free metallicity vs. APOGEE\n(wide binaries: 37 pairs, no companion [M/H] - not testable)", fontsize=9)
fig.tight_layout()
fig.savefig(R / "fig_indep_summary.png", dpi=140)
print("ok")
