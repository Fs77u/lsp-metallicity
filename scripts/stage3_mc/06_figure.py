"""Stage 3 / figure: amplitudes and SMC/LMC odds ratios per M_I bin. Output: OUT/fig_mc_ogle3.png"""
import importlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
plt.rcParams["font.family"] = "IPAGothic"

sf = importlib.import_module("05_scalefree")
mh = importlib.import_module("03_rates").mh
T = 0.012
C_LMC, C_SMC, C_M1, C_M2 = "#257de0", "#f47230", "#00a888", "#b07c00"
INK, INK2 = "#222222", "#6b6b6b"

L0, S0 = sf.load("lmc"), sf.load("smc")
bins = [b for b in sorted(set(L0.bin) & set(S0.bin)) if b not in ("nan",)]
mid = {b: np.mean([float(v) for v in b.strip("(]").split(",")]) for b in bins}

fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(colors=INK2)
    a.axvline(MI_TRGB, color=INK2, lw=1, ls=":")
    a.set_xlabel("M_I（RGB先端 = 点線）", color=INK)
    a.invert_xaxis()
# (a) pulsation amplitude
for D, col, lab in ((L0, C_LMC, "LMC"), (S0, C_SMC, "SMC")):
    for sp, mk, ls in (("O", "o", "-"), ("C", "s", "--")):
        g = D[D.sp == sp].groupby("bin").A_main.median()
        bb = [b for b in bins if b in g.index and (D[(D.sp == sp) & (D.bin == b)].shape[0] >= 30)]
        ax[0].plot([mid[b] for b in bb], [g[b] for b in bb], ls, marker=mk, color=col, lw=2, ms=7,
                   label=f"{lab} {'酸素過剰' if sp == 'O' else '炭素星'}")
ax[0].set_yscale("log")
ax[0].set_yticks([0.002, 0.005, 0.01, 0.02, 0.05]); ax[0].set_yticklabels(["0.002", "0.005", "0.01", "0.02", "0.05"]); ax[0].minorticks_off()
ax[0].set_ylabel("脈動振幅の中央値 [mag]", color=INK)
ax[0].set_title("(a) 脈動の振幅（SMCの酸素過剰星は約半分）", color=INK, fontsize=11, loc="left")
ax[0].legend(frameon=False, fontsize=8)
# (b),(c) per-bin OR
for k, sp in ((1, "O"), (2, "C")):
    for metric, col, mk, off, lab in (("fixed_pulsation", C_M1, "o", -0.04, "同じ光度・同じ脈動振幅で比較"),
                                       ("dominant", C_M2, "s", 0.04, "LSPが最大の揺れの割合")):
        xs, ys, lo, hi = [], [], [], []
        for b in bins:
            S = S0[(S0.sp == sp) & (S0.bin == b)].copy(); L = L0[(L0.sp == sp) & (L0.bin == b)].copy()
            if metric == "dominant":
                Tb = sf.table(S, L, "bin", lambda x: (x.Al > x.Am) & (x.Al >= T), lambda x: np.maximum(x.Al, x.Am) >= T)
            else:
                Tb = sf.table(S, L, "abin", lambda x: x.Al >= T, lambda x: x.Am > 0)
            if Tb.empty or Tb.a.sum() < 8 or Tb.c.sum() < 8 or (Tb.a + Tb.b).sum() < 40:
                continue
            OR, se = mh(Tb)
            xs.append(mid[b] + off); ys.append(OR); lo.append(OR * (1 - np.exp(-1.96 * se))); hi.append(OR * (np.exp(1.96 * se) - 1))
        ax[k].errorbar(xs, ys, yerr=[lo, hi], fmt=mk, color=col, ms=7, lw=2, capsize=0, label=lab)
    ax[k].axhline(1, color=INK2, lw=1)
    ax[k].set_yscale("log")
    ax[k].set_ylim(0.2, 5)
    ax[k].set_yticks([0.25, 0.5, 1, 2, 4]); ax[k].set_yticklabels(["0.25", "0.5", "1", "2", "4"]); ax[k].minorticks_off()
    ax[k].set_ylabel("SMC/LMC オッズ比（>1 = 低金属SMCでLSPが多い）", color=INK, fontsize=9)
    if sp == "O":
        ax[k].axhspan(1.25, 2.2, xmin=0, xmax=1, color="#cccccc", alpha=0.35, lw=0)
        ax[k].text(0.98, 0.70, "事前の予測", color=INK2, fontsize=8, transform=ax[k].transAxes, ha="right")
    ax[k].set_title(f"({'b' if sp == 'O' else 'c'}) {'酸素過剰星' if sp == 'O' else '炭素星'}のLSP（振幅{T}等以上）",
                    color=INK, fontsize=11, loc="left")
    ax[k].legend(frameon=False, fontsize=8, loc="lower left")
plt.tight_layout()
plt.savefig(OUT / "fig_mc_ogle3.png", dpi=200)
print("saved")
