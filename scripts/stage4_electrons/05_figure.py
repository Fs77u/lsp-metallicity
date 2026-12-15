"""P10 summary figure (4 panels)."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results" / "stage4_electrons"
for f in font_manager.findSystemFonts():
    if "CJK" in f or "ipag" in f.lower():
        font_manager.fontManager.addfont(f)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=f).get_name(); break
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "font.size": 10})

mc = pd.read_csv(R / "model_comparison.csv")
W = pd.read_csv(R / "saha_weights_logpg2.5.csv", index_col=0)
sg = pd.read_csv(R / "a_required_sigscan.csv")
atm = pd.read_csv(R / "atm_a_eff.csv")
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))

# (a) AIC differences, main sample
a = ax[0, 0]
m = mc[(mc["sample"] == "main") & (mc.y == "lsp_dom")].set_index("model")
names = [("M_Fe", "[Fe/H]"), ("M_e", "電子供給量\n(Saha重み)"), ("M_flat", "Mg+Si+Fe\n(重みなし)"),
         ("M_NaCaAl", "Na+Ca+Al"), ("M_Mg", "[Mg/H]"), ("M_O", "[O/H]")]
v = [m.loc[k, "AIC"] - m.loc["M_e", "AIC"] for k, _ in names]
a.bar(range(len(v)), v, color=C[0], width=0.6)
a.axhspan(-2, 2, color="#e6e6e6", zorder=0)
a.axhline(0, color=INK2, lw=1)
a.set_xticks(range(len(v))); a.set_xticklabels([n for _, n in names], fontsize=8.5)
a.set_ylabel("AIC − AIC(電子供給量)  （正=電子供給量より悪い）")
a.set_title("(a) どの物差しが一番よく効くか（2,720星）", loc="left", color=INK)
a.text(0.02, 0.95, "灰色の帯 = ±2：区別できない範囲", transform=a.transAxes, color=INK2, fontsize=8.5, va="top")
for i, x in enumerate(v):
    a.text(i, x + (0.15 if x >= 0 else -0.15), f"{x:+.1f}", ha="center", va="bottom" if x >= 0 else "top", color=INK, fontsize=8.5)

# (b) Saha weights vs layer temperature
b = ax[0, 1]
for i, el in enumerate(["Mg", "Na", "Ca", "Al", "Fe", "Si"]):  # noqa
    b.plot(W.index, W[el], color=C[i], lw=2)
    b.text(W.index[-1] + 15, W[el].iloc[-1] + {"Na": -0.012, "Al": 0.012, "Ca": 0.0}.get(el, 0), el, color=INK, va="center", fontsize=9)
b.axvspan(0.84 * 3600, 0.84 * 3900, color="#e6e6e6", zorder=0)
b.set_xlabel("上層の温度 [K]（log P_gas = 2.5）"); b.set_ylabel("自由電子の取り分")
b.set_title("(b) 電子を出しているのはどの元素か（理論）", loc="left", color=INK)
b.text(0.84 * 3600 + 10, 0.47, "このサンプルの\n主な温度帯", color=INK2, fontsize=8.5)
b.set_xlim(2600, 4100)

# (c) coefficient by Teff band
c = ax[1, 0]
bands = ["T<=3600", "3600-3850", "T>3850"]
labs = ["3600 K以下", "3600–3850 K", ">3850 K"]
for j, (mod, col, nm) in enumerate([("M_Fe", "FE_H", "[Fe/H]"), ("M_e", "E_saha", "電子供給量"), ("M_O", "O_H", "[O/H]")]):
    y = [mc[(mc["sample"] == s) & (mc.model == mod)][col].iloc[0] for s in bands]
    e = [mc[(mc["sample"] == s) & (mc.model == mod)][col + "_se"].iloc[0] for s in bands]
    xs = np.arange(3) + (j - 1) * 0.2
    c.errorbar(xs, y, yerr=e, fmt="o", ms=7, color=C[j], lw=2, capsize=0, label=nm)
c.axhline(0, color=INK2, lw=1)
c.set_xticks(range(3)); c.set_xticklabels(labs)
c.set_ylabel("傾き β（/dex, 負=低金属ほどLSP多）"); c.set_xlabel("星の表面温度 TEFF")
c.set_title("(c) 温度帯ごとの傾き", loc="left", color=INK)
c.legend(frameon=False, fontsize=9, loc="lower left")

# (d) magnitude: required a vs drive spread, and the H- value
d = ax[1, 1]
for i, q in enumerate(sorted(sg.q.unique())):
    s = sg[sg.q == q].dropna()
    d.plot(s.sig_g, s.a_req_apogee, "o-", color=C[i], lw=2, ms=7, label=f"観測β=−0.36に要る a（q={q:g}）")
lo, hi = atm.a_eff.quantile(0.1), atm.a_eff.quantile(0.9)
d.axhspan(lo, hi, color=C[2], alpha=0.25, lw=0)
d.text(1.0, hi - 0.04, f"H-冷却の予想 a = {lo:.2f}–{hi:.2f}", color=INK, fontsize=9)
d.axvspan(0.3, 0.8, color="#e6e6e6", zorder=0)
d.text(0.33, 0.52, "PR #12で\n許された幅", color=INK2, fontsize=8.5)
d.set_xlabel("駆動の強さの星ごとのばらつき σ_g（自然対数）"); d.set_ylabel("起きやすさの金属指数 a")
d.set_title("(d) 大きさの見積もり：H-は「強すぎる」側", loc="left", color=INK)
d.legend(frameon=False, fontsize=8.5, loc="lower right")
fig.tight_layout()
fig.savefig(R / "fig_p10_summary.png", dpi=150)
print("saved")
