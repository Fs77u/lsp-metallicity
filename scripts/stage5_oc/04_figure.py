"""Stage 5 OC: summary figure (results/stage5_oc/fig_oc_summary.png)."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

R = Path(__file__).resolve().parents[2] / "results" / "stage5_oc"
v = pd.read_csv(R / "variants.csv")
gb = json.load(open(R / "gc_bias.json"))
oc_b = v[(v.test == "B") & (v.variant == "main")].iloc[0]
w = np.array([1 / gb["all"]["sigma"] ** 2, 1 / oc_b.sigma ** 2])
comb = (gb["all"]["delta"] * w[0] + oc_b.est * w[1]) / w.sum(), 1 / np.sqrt(w.sum())

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
rows = [("Open clusters (vs. cluster median)", oc_b.est, oc_b.sigma, int(oc_b.n)),
        ("Globular clusters, within cluster", gb["all"]["delta"], gb["all"]["sigma"], gb["all"]["n"]),
        ("  GCs with [Fe/H] > -1.5", gb["feh_gt_-1.5"]["delta"], gb["feh_gt_-1.5"]["sigma"], gb["feh_gt_-1.5"]["n"]),
        ("Combined (OC + all GC)", comb[0], comb[1], int(oc_b.n) + gb["all"]["n"])]
for k, (lab, e, s, n) in enumerate(rows[::-1]):
    ax[0].errorbar(e, k, xerr=2 * s, fmt="o", color="k" if "Combined" in lab else "C0", capsize=3)
    ax[0].text(0.33, k, f"N={n}", va="center", fontsize=8)
ax[0].set_yticks(range(len(rows)), [r[0] for r in rows[::-1]], fontsize=8)
ax[0].axvline(0, color="grey", lw=0.8)
ax[0].axvline(-0.04, color="C3", ls="--", lw=1)
ax[0].text(-0.042, len(rows) - 0.55, "whole effect\nfrom bias", color="C3", fontsize=7, ha="right")
ax[0].set_xlim(-0.32, 0.42)
ax[0].set_xlabel(r"$\delta$ = XP [M/H] of LSP minus non-LSP LPVs (dex)")
ax[0].set_title("Do LSP stars read metal-poor? (same birth cloud)", fontsize=9)

I = v[v.test == "I"].set_index("variant")
rows2 = [("Open clusters (OCCAM scale)", *I.loc["main (OCCAM scale)", ["est", "sigma", "n"]]),
         ("OCs incl. doubtful clusters", *I.loc["incl. bad_oc", ["est", "sigma", "n"]]),
         ("Globular clusters (PR #26)", -1.05, 0.23, 394),
         ("OC + GC joint", *I.loc["joint OC+GC (+GC indicator)", ["est", "sigma", "n"]]),
         ("Field, APOGEE (headline)", -0.36, 0.12, 2723)]
for k, (lab, e, s, n) in enumerate(rows2[::-1]):
    ax[1].errorbar(e, k, xerr=2 * s, fmt="o", color="C3" if "Field" in lab else "C0", capsize=3)
    ax[1].text(2.1, k, f"N={int(n)}", va="center", fontsize=8)
ax[1].set_yticks(range(len(rows2)), [r[0] for r in rows2[::-1]], fontsize=8)
ax[1].axvline(0, color="grey", lw=0.8)
ax[1].set_xlim(-4, 2.9)
ax[1].set_xlabel(r"$\beta$ (logit LSP fraction per dex of cluster metallicity)")
ax[1].set_title("LSP fraction vs. cluster metallicity", fontsize=9)
fig.text(0.01, 0.01, "error bars: 2 sigma (cluster bootstrap)", fontsize=7)
fig.tight_layout()
fig.savefig(R / "fig_oc_summary.png", dpi=150)
print("combined", comb)
