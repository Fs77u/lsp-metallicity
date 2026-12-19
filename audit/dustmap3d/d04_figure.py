"""Forest plot of beta per extinction variant. Usage: python d04_figure.py results.json OUT.png"""
import json, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
o = json.load(open(sys.argv[1]))
V = list(o["variants"]); S = [("combined spectroscopic", "3 spectroscopic surveys (IVW)"), ("xp", "XP wide sample (174k)")]
fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
for ax, (k, t) in zip(axs, S):
    for i, v in enumerate(V):
        r = o["variants"][v][k]
        ax.errorbar(r["beta"], -i, xerr=r["se"], fmt="o", color="#1f5fa8" if i else "#444", capsize=3)
    r0 = o["variants"][V[0]][k]
    ax.axvspan(r0["beta"] - r0["se"], r0["beta"] + r0["se"], color="0.9", zorder=0)
    ax.axvline(0, color="0.6", lw=0.8); ax.set_title(t, fontsize=10); ax.set_xlabel(r"$\beta$ (per dex)")
axs[0].set_yticks([-i for i in range(len(V))]); axs[0].set_yticklabels(V, fontsize=8)
fig.suptitle("LSP-metallicity slope vs. extinction correction (grey band = paper value $\\pm1\\sigma$)", fontsize=10)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
