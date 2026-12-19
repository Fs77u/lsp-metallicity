"""Version 4 figures: Fig. 7 (within clusters, redrawn from the values in the text, adds the [Fe/H]<=-1.5 row
and the APOGEE row), Fig. 6 (label fixed to Pawlak+2024, panel c removed), Fig. 4 (summary, from v4_numbers.json).
Usage: python paper/v4/make_figs_v4.py   (run from the repository root)"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image, ImageDraw, ImageFont

FIG = Path("paper/figures")

# ---------------- Fig. 7 (within-cluster offsets; incidence vs cluster metallicity)
left = [("Open clusters, XP (vs. cluster median)", 0.08, 0.11, "N=31"),
        ("Globular clusters, XP, all", 0.02, 0.04, "N=255"),
        ("  GCs with [Fe/H] > -1.5", 0.06, 0.04, "33 clusters"),
        ("  GCs with [Fe/H] <= -1.5", -0.06, 0.07, "N=74, 15 cl."),
        ("Combined XP (OC + all GC)", 0.03, 0.04, "N=286"),
        ("Globular clusters, APOGEE DR17", -0.03, 0.06, "N=41, 10 cl.")]
right = [("Open clusters (OCCAM scale)", -0.97, 1.20, "N=54"),
         ("OCs incl. doubtful clusters", -0.97, 0.69, "N=163"),
         ("Globular clusters, all", -1.05, 0.23, "N=394"),
         ("GCs, beyond 2 half-light radii", -0.59, 0.48, "N=121"),
         ("GCs, dominant amplitude < 0.1 mag", -0.38, 0.30, ""),
         ("GCs, + log pulsation amplitude", 1.00, 0.45, "N=284"),
         ("Field, APOGEE DR17", -0.36, 0.11, "N=2723")]
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
for ax, rows, xl, title in [(axs[0], left, r"$\delta$ = [M/H] of LSP minus non-LSP variables (dex)",
                             "Do LSP stars read metal-poor? (same cluster)"),
                            (axs[1], right, r"$\beta$ (logit LSP fraction per dex of cluster [Fe/H])",
                             "LSP fraction vs. cluster metallicity")]:
    y = np.arange(len(rows))[::-1]
    for yi, (lab, v, s, n) in zip(y, rows):
        c = "k" if lab.startswith("Combined") else ("#c0392b" if "Field" in lab else ("#e67e22" if "APOGEE" in lab or "<=" in lab else "#1f77b4"))
        ax.errorbar(v, yi, xerr=2 * s, fmt="o", color=c, capsize=3)
        ax.text(1.02, yi, n, transform=ax.get_yaxis_transform(), va="center", fontsize=8)
    ax.axvline(0, color="grey", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax.set_xlabel(xl, fontsize=9); ax.set_title(title, fontsize=9)
axs[0].axvline(-0.04, color="r", ls="--", lw=1)
axs[0].text(-0.04, len(left) - 0.4, "whole effect\nfrom bias", color="r", fontsize=7, ha="right")
fig.text(0.01, 0.01, "error bars: 2 sigma (cluster bootstrap)", fontsize=7)
fig.tight_layout(); fig.savefig(FIG / "fig7_within_clusters.png", dpi=150); plt.close(fig)

# ---------------- Fig. 6: fix the method label and drop panel (c)
src = Path("paper/v4/fig6_pawlak_v3.png")
if not src.exists():
    Image.open(FIG / "fig6_pawlak.png").save(src)
im = Image.open(src).convert("RGB")
im = im.crop((0, 0, 1310, im.size[1]))
d = ImageDraw.Draw(im)
try:
    font = ImageFont.truetype("DejaVuSans.ttf", 19); fs = ImageFont.truetype("DejaVuSans.ttf", 17)
except OSError:
    font = fs = ImageFont.load_default()
d.rectangle((225, 18, 650, 72), fill="white")
d.text((437, 33), "(a) Pawlak+2024 method, same stars:", fill="black", font=font, anchor="mm")
d.text((437, 59), "only the metallicity scale changes", fill="black", font=font, anchor="mm")
d.rectangle((40, 142, 192, 165), fill="white")
d.text((187, 153), "(Pawlak+2024)", fill="black", font=fs, anchor="rm")
im.save(FIG / "fig6_pawlak.png")

# ---------------- Fig. 4 summary
num = Path("paper/v4/v4_numbers.json")
if num.exists():
    rows = json.loads(num.read_text())["fig4"]
    colors = {"spec": "#333333", "xgb": "#2a6fdb", "amp": "#16a085", "ind": "#c0392b"}
    fig, ax = plt.subplots(figsize=(5.6, 6.0))
    y = np.arange(len(rows))[::-1]
    colors["re"] = "#333333"
    for yi, (lab, b, s, g) in zip(y, rows):
        if g == "re":
            ax.errorbar(b, yi, xerr=[[b - s[0]], [s[1] - b]], fmt="D", mfc="white", color=colors[g], ms=4, capsize=3, lw=1.2, ls="--")
        else:
            ax.errorbar(b, yi, xerr=s, fmt="o", color=colors[g], ms=4, capsize=2, lw=1.2)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
    ax.set_xlabel(r"$\beta = \partial\,\mathrm{logit}\,P(\mathrm{LSP})/\partial[\mathrm{M/H}]$  (per dex, $1\sigma$)", fontsize=8)
    handles = [plt.Line2D([], [], color=colors[k], marker=("D" if k == "re" else "o"), mfc=("white" if k == "re" else colors[k]), ls="", label=l) for k, l in
               [("spec", "spectroscopic [Fe/H] (*: pre-registered)"), ("re", "random effects, 95% interval"), ("xgb", "Gaia XP [M/H]"),
                ("amp", "split by pulsation amplitude"), ("ind", "bulge / clusters / photometric")]]
    ax.legend(handles=handles, fontsize=6.5, frameon=False, loc="upper center", bbox_to_anchor=(0.3, -0.09), ncol=2)
    fig.tight_layout(); fig.savefig(FIG / "fig4_beta_summary.png", dpi=200); plt.close(fig)
print("done")
