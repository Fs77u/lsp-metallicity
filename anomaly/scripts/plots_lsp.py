"""「LSPっぽいのに妙な星」の全体図"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": ["WenQuanYi Zen Hei", "DejaVu Sans"]})
A = pd.read_csv("anomaly/data/lsp_all.csv.gz")
T = pd.read_csv("anomaly/data/lsp_screened.csv")
BG = "#b9c0c9"
COL = {"promising": "#d1495b", "binary_astrometric": "#edae49", "artifact_crowding": "#6b4c9a", "artifact_bright": "#555"}
T["lab"] = T.triage.str.split(";").str[0]
planes = [(np.log10(A.P_short), np.log10(A.P_long), np.log10(T.P_short), np.log10(T.P_long), "log 脈動周期 [日]", "log LSP周期 [日]"),
          (np.log10(A.ampG_long), A.ir_excess, np.log10(T.ampG_long), T.ir_excess, "log LSP振幅 (G)", "赤外超過 Ks−W3 残差 [mag]"),
          (A.mh, A.ir_excess, T.mh, T.ir_excess, "[M/H] GSP-Phot（参考）", "赤外超過 Ks−W3 残差 [mag]"),
          (np.log10(A.P_long), np.log10(A.rvamp), np.log10(T.P_long), np.log10(T.rvamp), "log LSP周期", "log RV振幅 [km/s]")]
fig, axs = plt.subplots(1, 4, figsize=(17, 4))
for ax, (x, y, tx, ty, xl, yl) in zip(axs, planes):
    ax.scatter(x, y, s=1, c=BG, alpha=0.3, lw=0, rasterized=True)
    for k, c in COL.items():
        m = T.lab == k
        ax.scatter(tx[m], ty[m], s=10, c=c, lw=0, label=f"{k} ({m.sum()})")
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    lo, hi = np.nanpercentile(y, [0.3, 99.7]); ax.set_ylim(lo - 0.3 * (hi - lo), hi + 0.3 * (hi - lo))
axs[0].legend(frameon=False, markerscale=2)
fig.suptitle(f"LSP候補 {len(A):,}件（灰）と「妙なLSP」上位100（色＝一次仕分け）", x=0.01, ha="left")
fig.tight_layout()
fig.savefig("anomaly/figs/lsp_odd_overview.png", dpi=130)
print("ok")
