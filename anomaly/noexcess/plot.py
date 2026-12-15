"""ちり無しLSP星(NX)の概要図: anomaly/noexcess/figs/noexcess_overview.png（analyze.py の後に実行）"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
try:
    import matplotlib_fontja  # noqa: F401  日本語フォント（pip install matplotlib-fontja）
except ImportError:
    pass

HERE = os.path.dirname(os.path.abspath(__file__))
S = pd.read_pickle("/tmp/noexcess_S.pkl")
C = {"EX": "#257de0", "NX": "#f47230", "mid": "#00b894"}
LAB = {"EX": "赤外超過あり (EX)", "NX": "赤外超過なし (NX)", "mid": "中間"}
plt.rcParams.update({"font.family": ["IPAexGothic", "DejaVu Sans"], "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#999", "axes.labelcolor": "#191919",
                     "xtick.color": "#666", "ytick.color": "#666", "font.size": 9})
fig, ax = plt.subplots(2, 2, figsize=(10, 8))

a = ax[0, 0]
for g in ["EX", "mid", "NX"]:
    d = S[S.grp == g]
    a.scatter(d.ampG_long, d.ir_excess, s=8, c=C[g], alpha=.6, lw=0, label=f"{LAB[g]} {len(d)}")
a.axhline(-0.042, c="#666", lw=1, ls="--"); a.set_xscale("log")
a.set(xlabel="LSP振幅 A_G [mag]", ylabel="赤外超過（Ks−W3 残差）[mag]", title="(a) LSP振幅>0.1magの3,582星")
a.legend(frameon=False, loc="upper left")

a = ax[0, 1]
bins = np.linspace(-0.6, 1.6, 45)
for g in ["EX", "NX"]:
    a.hist(S[S.grp == g].w13_excess, bins=bins, density=True, histtype="step", lw=2, color=C[g], label=LAB[g])
a.set(xlabel="WISEだけで測った超過（W1−W3 残差）[mag]", ylabel="割合（正規化）",
      title="(b) 2MASSを使わなくても『ちり無し』のまま")
a.legend(frameon=False)

a = ax[1, 0]
bins = np.linspace(1.2, 3.4, 40)
for g in ["EX", "NX"]:
    a.hist(S[S.grp == g].lsp_bp_over_rp, bins=bins, density=True, histtype="step", lw=2, color=C[g], label=LAB[g])
a.set(xlabel="LSP成分の BP振幅 / RP振幅", ylabel="割合（正規化）",
      title="(c) NXはLSPの明るさ変化が『青い側で大きい』")
a.legend(frameon=False)

a = ax[1, 1]
e = pd.cut(S.ir_excess, [-1, -0.042, 0.1, 0.2, 0.3, 0.5, 0.8, 5])
m = S.groupby(e, observed=True).mh_xgboost.agg(["median", "count",
                                                  lambda x: 1.253 * x.std() / np.sqrt(x.count())])
xc = np.arange(len(m))
a.errorbar(xc, m["median"], yerr=m.iloc[:, 2], fmt="o", ms=8, color="#257de0", ecolor="#999", capsize=3)
a.scatter([0], [m["median"].iloc[0]], s=80, c=C["NX"], zorder=3)
a.set_xticks(xc, ["NX", "-0.04〜0.1", "0.1〜0.2", "0.2〜0.3", "0.3〜0.5", "0.5〜0.8", ">0.8"], rotation=30)
a.set(xlabel="赤外超過のビン [mag]", ylabel="XGBoost [M/H] 中央値",
      title="(d) NXは金属が乏しくない（予測(a)と逆向き）")
a.text(0.02, 0.03, "注: ちりの多い星はXGBoostが低めに出る癖あり\n同じ場所の星と比べた接線速度は差なし",
       transform=a.transAxes, color="#666", fontsize=8)
fig.tight_layout()
os.makedirs(os.path.join(HERE, "figs"), exist_ok=True)
fig.savefig(os.path.join(HERE, "figs", "noexcess_overview.png"), dpi=130)
