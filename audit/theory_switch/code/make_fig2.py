"""Figure 2: gamma_W / gamma_S per survey, survey [Fe/H] vs Gaia XP [M/H] (same stars). Usage: python make_fig2.py RESULTS_DIR OUT.png"""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/ipafont-gothic/ipag.ttf"); plt.rcParams["font.family"] = "IPAGothic"
r = json.loads((Path(sys.argv[1]) / "results_discrepancy.json").read_text())["C1"]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for j, (fe, xp, title) in enumerate((("survey_FE_on_XP_stars", "XP", "脈動が強い星"), ("FE_W_on_XP_stars", "XP_W", "脈動が弱い星"))):
    for i, k in enumerate(("GALAH", "DR19", "APOGEE")):
        a, b = r[fe][k], r[xp][k]
        ax[j].errorbar(i - 0.12, a["coef"], yerr=a["se"], fmt="o", color="#d0704a", capsize=4, label="各サーベイの金属量の目盛り" if i == 0 else None)
        ax[j].errorbar(i + 0.12, b["coef"], yerr=b["se"], fmt="s", color="#4a7bd0", capsize=4, label="Gaiaの共通の目盛り" if i == 0 else None)
    ax[j].axhline(0, color="k", lw=0.8); ax[j].set_xticks([0, 1, 2]); ax[j].set_xticklabels(["GALAH", "DR19", "APOGEE"])
    ax[j].set_title(title); ax[j].legend(fontsize=8, loc="lower left")
ax[0].set_ylabel("金属量が増えるとLSPの揺れ幅がどう変わるか\n(マイナス = 金属が少ないほど大きく揺れる)")
fig.suptitle("同じ星で、金属量の目盛りをGaiaの共通のものにそろえると、3つのサーベイの食い違いが消える")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
