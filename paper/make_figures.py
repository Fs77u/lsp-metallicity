"""Figures 1 and 4 of the paper draft.

Fig. 1: raw LSP fraction vs [M/H] for kinematic populations (rates_gaia.csv, from PR #25).
Fig. 4: summary of the metallicity coefficient beta across all tests. The numbers are copied
from the reports of PRs #18-#26 (see paper/README.md for the source of each row).

Run: python paper/make_figures.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"

plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8})

# ---------------------------------------------------------------- Fig. 1
rates = pd.read_csv(FIG / "rates_gaia.csv")
centres = {"(-3.0, -1.5]": -1.75, "(-1.5, -1.0]": -1.25, "(-1.0, -0.7]": -0.85,
           "(-0.7, -0.4]": -0.55, "(-0.4, -0.1]": -0.25, "(-0.1, 1.0]": 0.1}
rates["x"] = rates["mhb"].map(centres)
rates["err"] = np.sqrt(rates["lsp"] * (1 - rates["lsp"]) / rates["n"])
style = {"thin": ("#2a6fdb", "o", "thin disc"),
         "thick": ("#e08a00", "s", "thick disc"),
         "halo": ("#c0392b", "^", "halo-like kinematics")}
fig, ax = plt.subplots(figsize=(3.6, 2.9))
for pop, (c, m, lab) in style.items():
    d = rates[(rates.pop_kin == pop) & (rates.n >= 100)].sort_values("x")
    ax.errorbar(d.x, d.lsp, yerr=d.err, color=c, marker=m, ms=4, lw=1.2,
                capsize=2, label=f"{lab}")
ax.set_xlabel("[M/H] (Gaia XP, XGBoost)")
ax.set_ylabel("LSP fraction (dominant period)")
ax.legend(frameon=False, fontsize=8)
ax.set_title("Raw LSP fraction, 174 290 LPVs", fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "fig1_fraction.png", dpi=200)
plt.close(fig)

# ---------------------------------------------------------------- Fig. 4
# (label, beta, sigma, group); asymmetric ranges given as (lo, hi) instead of sigma
rows = [
    ("APOGEE DR17 [Fe/H], 2 723 stars (headline)", -0.36, 0.12, "spec"),
    ("APOGEE, same stars: APOGEE [Fe/H]", -0.47, 0.12, "spec"),
    ("APOGEE, same stars: XGBoost [M/H]", -0.64, 0.12, "spec"),
    ("GSP-Spec (strict flags), 3 kpc", -0.54, 0.26, "spec"),
    ("XGBoost, 174 290 LPVs, all luminosities", -0.441, 0.016, "xgb"),
    ("  + population dummies", -0.433, 0.017, "xgb"),
    ("  thin disc only", -0.40, 0.03, "xgb"),
    ("  thick disc only", -0.44, 0.03, "xgb"),
    ("  halo-like only", -0.49, 0.03, "xgb"),
    ("  near the RGB tip, |dK|<0.3", -0.86, 0.04, "xgb"),
    ("Selection-corrected, all luminosities", (-1.1, -0.8), None, "sel"),
    ("Selection-corrected, -3.8<M_RP<-2", (-1.8, -1.3), None, "sel"),
    ("OGLE-III bulge (coeval), 0-1 mag below tip", -0.42, 0.05, "ind"),
    ("Globular clusters, cluster [Fe/H] (Harris)", -1.05, 0.23, "ind"),
    ("Globular clusters, one cluster one vote", -0.52, 0.16, "ind"),
]
colors = {"spec": "#555555", "xgb": "#2a6fdb", "sel": "#8e44ad", "ind": "#c0392b"}
fig, ax = plt.subplots(figsize=(5.4, 4.4))
y = np.arange(len(rows))[::-1]
for yi, (lab, b, s, g) in zip(y, rows):
    c = colors[g]
    if isinstance(b, tuple):
        ax.plot(b, [yi, yi], color=c, lw=4, solid_capstyle="butt", alpha=0.7)
    else:
        ax.errorbar(b, yi, xerr=s, fmt="o", color=c, ms=4, capsize=2, lw=1.2)
ax.axvline(0, color="k", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=7.5)
ax.set_xlabel(r"$\beta = \partial\,\mathrm{logit}\,P(\mathrm{LSP})/\partial[\mathrm{M/H}]$  (per dex, $1\sigma$)")
ax.set_xlim(-2.9, 0.3)
handles = [plt.Line2D([], [], color=colors[k], marker="o", ls="", label=l) for k, l in
           [("spec", "spectroscopic [Fe/H]"), ("xgb", "Gaia XP [M/H] (XGBoost)"),
            ("sel", "after injection-recovery correction (range)"),
            ("ind", "coeval / spectrum-independent")]]
ax.legend(handles=handles, fontsize=7, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(FIG / "fig4_beta_summary.png", dpi=200)
plt.close(fig)
print("wrote", FIG / "fig1_fraction.png", FIG / "fig4_beta_summary.png")
