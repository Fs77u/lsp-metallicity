"""第6段 P24 の図: results/stage6_tdc_top.csv, stage6_tdc_slopes.csv, stage6_tdc_ccrit.csv -> results/stage6_tdc.png"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
top = pd.read_csv(ROOT / "results/stage6_tdc_top.csv")
sl = pd.read_csv(ROOT / "results/stage6_tdc_slopes.csv")
cc = pd.read_csv(ROOT / "results/stage6_tdc_ccrit.csv")
fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
cols = {3.2: "#4C72B0", 3.4: "#DD8452", 3.6: "#55A868"}
for cnu, a, lab in ((0.0, ax[0], "growth rate η (no viscosity)"), (1.0, ax[2], "η + viscous damping (c_ν=1)")):
    b = top[(top["var"] == "base") & (top.cnu == cnu)]
    for (M, L), g in b.groupby(["M", "logL"]):
        g = g.sort_values("Z")
        a.plot(g.Z, g.eta_tot, "o-" if M == 1.0 else "s--", color=cols[L], label=f"M={M}, logL={L}")
    a.set_xscale("log"); a.set_xlabel("Z"); a.set_ylabel(lab + "  [1/t_dyn]"); a.axhline(0, color="k", lw=0.5)
    a.set_title("base (non-local a=1)")
ax[0].legend(fontsize=7)
s0 = sl[(sl.cnu == 0.0)]
vars_ = list(dict.fromkeys(["p22", "a0", "a05", "base", "a2", "pt1", "al16", "al22", "kap15", "t05", "t2", "fixT"]))
vars_ = [v for v in vars_ if v in set(s0["var"])]
for i, v in enumerate(vars_):
    g = s0[s0["var"] == v]
    ax[1].scatter(np.full(len(g), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(g)), g.s, s=14,
                  c=["#4C72B0" if m == 1.0 else "#C44E52" for m in g.M])
ax[1].axhspan(-2, -0.3, color="#55A868", alpha=0.15, label="pass (≤ -0.3)")
ax[1].axhline(0, color="k", lw=0.5)
ax[1].set_xticks(range(len(vars_))); ax[1].set_xticklabels(vars_, rotation=60, fontsize=8)
ax[1].set_ylim(-1, 0.8); ax[1].set_ylabel("dlnη / dlnZ  (c_ν=0)"); ax[1].legend(fontsize=7, loc="upper left")
ax[1].set_title("observed pillar needs < 0")
for i, v in enumerate(vars_):
    g = cc[cc["var"] == v]
    ax[3].scatter(np.full(len(g), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(g)), g.dlnc_dlnZ, s=14,
                  c=["#4C72B0" if m == 1.0 else "#C44E52" for m in g.M])
ax[3].axhline(0, color="k", lw=0.5); ax[3].set_ylim(-1, 1)
ax[3].set_xticks(range(len(vars_))); ax[3].set_xticklabels(vars_, rotation=60, fontsize=8)
ax[3].set_ylabel("dln c_crit / dlnZ  (exploratory)"); ax[3].set_title("viscosity a mode survives (blue M=1, red 1.5)")
fig.tight_layout(); fig.savefig(ROOT / "results/stage6_tdc.png", dpi=130)
print("saved")
