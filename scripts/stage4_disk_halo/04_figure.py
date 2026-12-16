"""Stage 4 C2, step 4: summary figure results/stage4_disk_halo/fig_disk_halo.png"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results" / "stage4_disk_halo"
g = pd.read_csv(OUT / "tests_gaia.csv").set_index("model"); a = pd.read_csv(OUT / "tests_apogee.csv").set_index("model")
r = pd.read_csv(OUT / "rates_gaia.csv")
col = {"thin": "#2a6fdb", "thick": "#e08a00", "halo": "#c0392b"}
lab = {"thin": "薄い円盤 thin", "thick": "厚い円盤 thick", "halo": "ハロー halo"}
plt.rcParams["font.family"] = ["IPAGothic", "DejaVu Sans"]
f, ax = plt.subplots(1, 3, figsize=(15, 4.6))
mid = {"(-3.0, -1.5]": -1.75, "(-1.5, -1.0]": -1.25, "(-1.0, -0.7]": -0.85, "(-0.7, -0.4]": -0.55, "(-0.4, -0.1]": -0.25, "(-0.1, 1.0]": 0.1}
for p in ["thin", "thick", "halo"]:
    k = r[(r.pop_kin == p) & (r.n >= 100)]
    x = k.mhb.map(mid); e = np.sqrt(k.lsp * (1 - k.lsp) / k.n)
    ax[0].errorbar(x, k.lsp, e, marker="o", color=col[p], label=lab[p], capsize=2)
ax[0].set_xlabel("金属量 [M/H] (Gaia XGBoost)"); ax[0].set_ylabel("LSP率（支配周期がLSP）")
ax[0].set_title("① 集団ごとのLSP率（光度は未調整の生の値）"); ax[0].legend()
# offsets without / with metallicity
items = [("厚い円盤−薄い", "poe5 T1 no-mh (pop only)", "poe5 T1 +pop dummies", "thick"),
         ("ハロー−薄い", "poe5 T1 no-mh (pop only)", "poe5 T1 +pop dummies", "halo"),
         ("ハロー−薄い\n(確実な星)", "poe5 T4 confident pop only", "poe5 T4 confident +mh", "halo"),
         ("逆回り−順回り", "poe5 T4 retrograde only (poe10)", "poe5 T4 retrograde +mh (poe10)", "retro")]
xs = np.arange(len(items))
for j, (nm, m0, m1, c) in enumerate(items):
    ax[1].errorbar(j - 0.12, g.loc[m0, c], g.loc[m0, c + "_se"], fmt="s", color="gray", label="金属量を考えない" if j == 0 else None)
    ax[1].errorbar(j + 0.12, g.loc[m1, c], g.loc[m1, c + "_se"], fmt="o", color="k", label="同じ金属量で比べる" if j == 0 else None)
ax[1].axhline(0, color="k", lw=0.6); ax[1].set_xticks(xs, [i[0] for i in items])
ax[1].set_ylabel("LSPの出やすさの差（対数オッズ）"); ax[1].set_title("② 集団差は金属量でほぼ消える"); ax[1].legend()
bs = [("全体", g, "poe5 T0 pooled", "mh"), ("集団を考慮", g, "poe5 T1 +pop dummies", "mh"),
      ("薄い円盤だけ", g, "poe5 T2 within thin", "mh"), ("厚い円盤だけ", g, "poe5 T2 within thick", "mh"),
      ("ハローだけ", g, "poe5 T2 within halo", "mh"),
      ("APOGEE全体", a, "A0 pooled FE_H", "FE_H"), ("APOGEE低α", a, "A2 low-alpha only", "FE_H"),
      ("APOGEE高α", a, "A2 high-alpha only", "FE_H"), ("APOGEE運動薄", a, "A3 kin thin only", "FE_H")]
for j, (nm, t, m, c) in enumerate(bs):
    ax[2].errorbar(t.loc[m, c], -j, xerr=t.loc[m, c + "_se"], fmt="o", color="k" if t is g else "#7d3c98", capsize=2)
ax[2].set_yticks(-np.arange(len(bs)), [b[0] for b in bs]); ax[2].axvline(0, color="k", lw=0.6)
ax[2].set_xlabel("金属効果 β（負＝低金属ほどLSP多）"); ax[2].set_title("③ 集団の中でも同じ強さ")
plt.tight_layout(); plt.savefig(OUT / "fig_disk_halo.png", dpi=110)
