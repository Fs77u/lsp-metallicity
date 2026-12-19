"""Fig. 4 for v5: v4 rows + one-selection (3a1e5a1), epoch photometry (2b14556), GC per member giant (9a5512e)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
rows = json.loads(Path("paper/v4/v4_numbers.json").read_text())["fig4"]
rows = [[r[0].replace("parallel analysis", "re-analysis")] + r[1:] for r in rows]
i = [k for k, r in enumerate(rows) if r[0].startswith("Random effects, pre-reg.")][0] + 1
rows[i:i] = [["One selection, random eff., no DR19 flags (95%)*", -0.38, [-0.49, -0.28], "re"],
             ["One selection, random eff., DR19 flags (95%)*", -0.47, [-0.98, 0.04], "re"],
             ["Epoch photometry, all GALAH giants* (10,002)", -0.37, 0.05, "spec"],
             ["Epoch photometry, non-members* (5,469; red noise)", -0.30, 0.07, "spec"]]
j = [k for k, r in enumerate(rows) if r[0].startswith("Globular clusters*")][0] + 1
rows[j:j] = [["per member giant* (7,517 giants)", 0.32, 0.26, "ind"]]
colors = {"spec": "#333333", "xgb": "#2a6fdb", "amp": "#16a085", "ind": "#c0392b", "re": "#333333"}
fig, ax = plt.subplots(figsize=(5.6, 6.8)); y = np.arange(len(rows))[::-1]
for yi, (lab, b, s, g) in zip(y, rows):
    if g == "re": ax.errorbar(b, yi, xerr=[[b - s[0]], [s[1] - b]], fmt="D", mfc="white", color=colors[g], ms=4, capsize=3, lw=1.2)
    else: ax.errorbar(b, yi, xerr=s, fmt="o", color=colors[g], ms=4, capsize=2, lw=1.2)
ax.axvline(0, color="k", lw=0.8); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
ax.set_xlabel(r"$\beta = \partial\,\mathrm{logit}\,P(\mathrm{LSP})/\partial[\mathrm{M/H}]$  (per dex, $1\sigma$)", fontsize=8)
h = [plt.Line2D([], [], color=colors[k], marker=("D" if k == "re" else "o"), mfc=("white" if k == "re" else colors[k]), ls="", label=l) for k, l in
     [("spec", "spectroscopic [Fe/H] (*: pre-registered)"), ("re", "random effects, 95% interval"), ("xgb", "Gaia XP [M/H]"),
      ("amp", "split by pulsation amplitude"), ("ind", "bulge / clusters / photometric")]]
ax.legend(handles=h, fontsize=6.5, frameon=False, loc="upper center", bbox_to_anchor=(0.3, -0.08), ncol=2)
fig.tight_layout(); fig.savefig("paper/figures/fig4_beta_summary.png", dpi=200); print(len(rows))
