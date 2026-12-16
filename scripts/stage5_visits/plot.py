"""Figure: within-star Δ[M/H] and ΔTeff vs ΔG at the visit (binned), LSP vs control."""
import sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = pd.read_csv(sys.argv[1]); out = sys.argv[2]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for grp, col, lab in [("lsp", "#c0392b", "LSP stars"), ("ctl", "#2c7fb8", "non-LSP control")]:
    g = d[(d.grp == grp)].dropna(subset=["dG"]).copy()
    g = g[g.groupby("APOGEE_ID").dG.transform("count") >= 2]
    for y in ["mh_v", "teff_v", "dG"]:
        g[y + "c"] = g[y] - g.groupby("APOGEE_ID")[y].transform("mean")
    bins = np.linspace(-0.3, 0.3, 9)
    g["b"] = pd.cut(g.dGc, bins)
    for k, y, sc in [(0, "mh_vc", 1), (1, "teff_vc", 1)]:
        st = g.groupby("b", observed=True)[[y, "dGc"]].agg(["mean", "sem", "count"])
        m = st[(y, "count")] >= 10
        ax[k].errorbar(st[("dGc", "mean")][m], st[(y, "mean")][m], st[(y, "sem")][m], fmt="o-", color=col, label=lab, capsize=2)
ax[0].axhspan(-0.02, 0.02, color="0.9", zorder=0, label="±0.02 dex (pass band)")
ax[0].axhline(-0.04, ls="--", color="k", lw=0.8); ax[0].text(-0.28, -0.037, "pillar offset (−0.04 dex)", fontsize=8)
ax[0].set_xlabel("ΔG at visit (mag, + = fainter)"); ax[0].set_ylabel("Δ[M/H] visit − star mean (dex)")
ax[1].set_xlabel("ΔG at visit (mag, + = fainter)"); ax[1].set_ylabel("ΔTeff visit − star mean (K)")
ax[0].legend(fontsize=8); ax[0].set_title("[M/H] reading vs brightness (linear, averages out)"); ax[1].set_title("Teff reading vs brightness")
for a in ax: a.axhline(0, color="0.5", lw=0.5)
fig.tight_layout(); fig.savefig(out, dpi=130)
