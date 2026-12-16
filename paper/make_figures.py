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

# ---------------------------------------------------------------- Fig. 3
prof = pd.read_csv(FIG / "beta_profile.csv")
prof["x"] = 0.5 * (prof.dK_lo + prof.dK_hi)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
sty3 = [("mh_xgboost", "all", "#9aa5b8", "o", "XP [M/H], all"),
        ("mh_xgboost", "noMira", "#2a6fdb", "o", "XP [M/H], Miras removed"),
        ("mh_gspspec_strict", "all", "#c0392b", "s", "GSP-Spec (strict flags)")]
for mh, sel, c, m, lab in sty3:
    d = prof[(prof.mh == mh) & (prof.sel == sel)].sort_values("x")
    axs[0].errorbar(d.x, d.beta, yerr=d.se, color=c, marker=m, ms=4, lw=1.2, capsize=2, label=lab)
    axs[1].errorbar(d.x, d.amp_slope, yerr=d.amp_se, color=c, marker=m, ms=4, lw=1.2, capsize=2)
for ax in axs:
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.invert_xaxis()
    ax.set_xlabel(r"$\Delta K = M_{K_s} - M_{K_s}^{\rm TRGB}$ (mag; brighter $\rightarrow$)")
axs[0].set_ylabel(r"$\beta$ (per dex)")
axs[0].set_title("LSP incidence", fontsize=9)
axs[1].set_ylabel(r"$\mathrm{d}\log A_{\rm LSP}/\mathrm{d}[\mathrm{M/H}]$")
axs[1].set_title("LSP amplitude", fontsize=9)
axs[0].legend(frameon=False, fontsize=7, loc="lower left")
fig.tight_layout()
fig.savefig(FIG / "fig3_luminosity.png", dpi=200)
plt.close(fig)

# ---------------------------------------------------------------- Fig. 5
bins = pd.read_csv(FIG / "gc_bins.csv")
bx = {"(-2.5, -1.8]": -2.15, "(-1.8, -1.5]": -1.65, "(-1.5, -1.2]": -1.35,
      "(-1.2, -0.9]": -1.05, "(-0.9, -0.3]": -0.6}
bins["x"] = bins.feh.map(bx)
bins["err"] = np.sqrt(bins.lsp * (1 - bins.lsp) / bins.n)
rc = pd.read_csv(FIG / "gc_recheck.csv")
pick = [("G main (score>=3, lsp_dom)", "main (score $\\geq$3, dominant period)"),
        ("G lsp_any", "any-period LSP"),
        ("G score>=2", "score $\\geq$2"),
        ("G E(B-V)<0.3", "$E(B-V)<0.3$"),
        ("G one cluster one vote (n>=2)", "one cluster, one vote"),
        ("G [Fe/H]>-1.5", "[Fe/H] $>-1.5$"),
        ("G score>=1", "score $\\geq$1 (low-quality candidates)")]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1, 1.25]})
ax = axs[0]
ax.errorbar(bins.x, bins.lsp, yerr=bins.err, color="#c0392b", marker="o", ms=4, lw=1.2, capsize=2)
for _, r in bins.iterrows():
    ax.annotate(f"{r.n}/{r.ncl}", (r.x, r.lsp), textcoords="offset points", xytext=(4, 4), fontsize=6.5)
ax.set_xlabel("cluster [Fe/H] (Harris 1996, 2010 ed.)")
ax.set_ylabel("LSP fraction (dominant period)")
ax.set_title("Globular-cluster LPVs, $M_{G_{\\rm RP}}<-2$", fontsize=9)
ax = axs[1]
yy = np.arange(len(pick) + 1)[::-1]
ax.errorbar(-0.36, yy[0], xerr=0.12, fmt="o", color="#555555", ms=4, capsize=2)
for yi, (key, lab) in zip(yy[1:], pick):
    r = rc[rc.model == key].iloc[0]
    ax.errorbar(r.beta, yi, xerr=r.se_boot, fmt="o", color="#c0392b", ms=4, capsize=2)
ax.set_yticks(yy)
ax.set_yticklabels(["field, APOGEE (reference)"] + [p[1] for p in pick], fontsize=7)
ax.axvline(0, color="k", lw=0.8)
ax.set_xlabel(r"$\beta$ (per dex; cluster bootstrap)")
fig.tight_layout()
fig.savefig(FIG / "fig5_gc.png", dpi=200)
plt.close(fig)
print("wrote figs 3 and 5")
