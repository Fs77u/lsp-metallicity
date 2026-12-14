"""一次スクリーニング用の図

使い方: python anomaly/scripts/plots.py lpv|near
出力: anomaly/figs/{name}_overview.png, anomaly/figs/{name}_cards_*.png
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
name = sys.argv[1]
D, F = "anomaly/data", "anomaly/figs"
allc = pd.read_csv(f"{D}/{name}_scored.csv.gz")
top = pd.read_csv(f"{D}/{name}_top200_xm.csv")
fcols = [c for c in allc.columns if c.startswith("f_")]

BG, HI = "#b9c0c9", "#d1495b"
COL = {"new": "#d1495b", "obscure": "#edae49", "known": "#00798c", "unchecked": "#6b4c9a"}

# ---- 全体図: 母集団の中で上位200がどこにいるか ----
if name == "lpv":
    planes = [("f_logP", "f_log_ampG", "log 周期 [日]", "log G振幅"),
              ("f_bp_rp", "f_M_G", "BP−RP", "M_G"),
              ("f_log_ampG", "f_log_rvamp", "log G振幅", "log RV振幅"),
              ("f_logP", "f_mm_period_rv_phot", "log 周期", "log(P_phot/P_rv)")]
else:
    planes = [("f_bp_rp", "f_M_G", "BP−RP", "M_G"),
              ("f_bp_rp", "f_log_ruwe", "BP−RP", "log RUWE"),
              ("f_M_G", "f_dist_mismatch", "M_G", "log(d_GSPPhot/d_plx)"),
              ("f_bp_rp", "f_mm_teff_color", "BP−RP", "Teff残差")]
try:
    plt.rcParams["font.family"] = ["WenQuanYi Zen Hei", "DejaVu Sans"]
except Exception:
    pass

fig, axs = plt.subplots(1, len(planes) + 1, figsize=(4 * (len(planes) + 1), 3.6))
for ax, (x, y, xl, yl) in zip(axs, planes):
    if x not in allc or y not in allc:
        ax.set_visible(False)
        continue
    ax.scatter(allc[x], allc[y], s=1, c=BG, alpha=0.3, lw=0, rasterized=True)
    for k, c in COL.items():
        t = top[top.known_rank == k]
        ax.scatter(t[x], t[y], s=8, c=c, label=f"{k} ({len(t)})", lw=0)
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    if "M_G" in y:
        ax.invert_yaxis()
    lo, hi = np.nanpercentile(allc[x], [0.2, 99.8]); ax.set_xlim(lo, hi)
axs[0].legend(frameon=False, markerscale=2)
ax = axs[-1]
ax.hist(allc.anomaly_score, bins=100, color=BG)
ax.axvline(top.anomaly_score.min(), color=HI, lw=1)
ax.set_xlabel("異常スコア"); ax.set_yscale("log"); ax.set_title("上位200の境界（赤線）")
fig.suptitle(f"{name}: 全{len(allc):,}件（灰）と上位200（色=既知度）", x=0.01, ha="left")
fig.tight_layout()
fig.savefig(f"{F}/{name}_overview.png", dpi=130)

# ---- 候補カード: 各候補の「どの特徴量が何σずれているか」 ----
zcols = [c for c in allc.columns if c.startswith("z_")]
cand = top[top.known_rank != "known"].head(36).reset_index(drop=True)
per = 12
for page in range(int(np.ceil(len(cand) / per))):
    sub = cand.iloc[page * per:(page + 1) * per]
    fig, axs = plt.subplots(3, 4, figsize=(16, 10))
    for ax, (_, r) in zip(axs.flat, sub.iterrows()):
        z = r[zcols].astype(float).fillna(0).clip(-15, 15)
        z = z.reindex(z.abs().sort_values(ascending=False).index)[:10]
        ax.barh([s[2:] for s in z.index][::-1], z.values[::-1],
                color=[HI if abs(v) > 5 else BG for v in z.values[::-1]])
        ax.axvline(0, color="k", lw=0.5)
        ax.set_xlim(-15, 15)
        lab = r.main_id if isinstance(r.main_id, str) else "（未登録）"
        ax.set_title(f"#{int(r['rank'])} Gaia DR4 {r.source_id}\nG={r.phot_g_mean_mag:.1f}  {lab}  [{r.known_rank}]",
                     fontsize=7.5, loc="left")
        ax.tick_params(labelsize=6.5)
    for ax in axs.flat[len(sub):]:
        ax.set_visible(False)
    fig.suptitle("候補カード: 色・明るさ（LPVは周期・明るさ）が近い星の中央値からのズレ（IQR単位、±15でクリップ、赤=|z|>5）", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(f"{F}/{name}_cards_{page + 1}.png", dpi=110)
print("ok")
