"""Figure for the Japanese report. Usage: python make_fig.py RESULTS_DIR OUT.png"""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/ipafont-gothic/ipag.ttf"); plt.rcParams["font.family"] = "IPAGothic"
R = Path(sys.argv[1]); m = json.loads((R / "results_main.json").read_text()); e = json.loads((R / "explore_decomp.json").read_text())
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
lab = {"GALAH": "GALAH", "DR19_noflag": "DR19"}
x = 0
for k in ("GALAH", "DR19_noflag"):
    for r, c in (("W", "#4a7bd0"), ("S", "#d0704a")):
        g = m["P1"][k]["gamma_" + r]
        ax[0].errorbar(x, g["coef"], yerr=g["se"], fmt="o", color=c, capsize=4, label=("脈動が弱い星" if r == "W" else "脈動が強い星") if x < 2 else None)
        if r == "S":
            s = m["S1"][k]; ax[0].errorbar(x + 0.25, s["mean"], yerr=s["sd"], fmt="s", mfc="none", color="gray", capsize=4,
                                              label="見落としだけで予想される値" if x == 1 else None)
        x += 1
    x += 0.6
ax[0].axhline(0, color="k", lw=0.8); ax[0].set_xticks([0.5, 3.1]); ax[0].set_xticklabels(["GALAH", "DR19"])
ax[0].set_ylabel("金属量が増えるとLSPの揺れ幅がどう変わるか\n(マイナス = 金属が少ないほど大きく揺れる)")
ax[0].set_title("① LSPそのものの揺れ幅"); ax[0].legend(fontsize=8, loc="lower left")
x = 0
for k in ("GALAH", "DR19_noflag"):
    for r in ("W", "S"):
        v = e[k][r]
        ax[1].bar(x - 0.2, v["gamma"], 0.38, color="#7a5cc0", label="LSPの揺れ幅" if x == 0 else None)
        ax[1].bar(x + 0.2, v["delta"], 0.38, color="#58a65c", label="ふつうの脈動の揺れ幅" if x == 0 else None)
        x += 1
    x += 0.6
ax[1].axhline(0, color="k", lw=0.8); ax[1].set_xticks([0, 1, 2.6, 3.6]); ax[1].set_xticklabels(["GALAH\n脈動 弱", "GALAH\n脈動 強", "DR19\n脈動 弱", "DR19\n脈動 強"])
ax[1].set_title("② 脈動が強い星では、ふつうの脈動も\n金属が少ないほど大きくなり、差し引きゼロに"); ax[1].legend(fontsize=8, loc="lower left"); ax[1].set_ylabel("金属量が増えると揺れ幅がどう変わるか")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
