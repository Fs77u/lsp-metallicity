"""Figure for the Saio period problem: P_OCM/P_1O vs log L (results/ocm_period_problem.png)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
b = pd.read_csv(ROOT / "results" / "ocm_best.csv")
h = pd.read_csv(ROOT / "results" / "ocm_saio_hires.csv")
OM1O = 3.6  # median normalized radial first-overtone frequency of the grid
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
ax[0].axhspan(OM1O / 11, OM1O / 7, color="0.88", label="observed P_LSP/P_1O = 7-11")
sty = {"base": ("k", "o"), "alpha1.2_sameTeff": ("tab:blue", "s"), "alpha2.5_sameTeff": ("tab:cyan", "s"),
       "M0.8_thin": ("tab:orange", "^"), "M0.65_verythin": ("tab:red", "^"), "M2.0": ("tab:brown", "v"),
       "turb1": ("tab:green", "D"), "Z0.0004": ("tab:purple", "P"), "alpha1.2_cool": ("tab:olive", "x")}
d = b[(b.conv == "dLc") & (b.omega_r < 1.3)]
for v, (c, m) in sty.items():
    g = d[d.variant == v].sort_values("logL")
    ax[0].plot(g.logL, g.omega_r, color=c, marker=m, ms=5, lw=1, label=f"dLc: {v}")
s = pd.concat([b[(b.conv == "saio")][["variant", "logL", "omega_r"]], h[["variant", "logL", "omega_r"]]]).dropna()
s = s[s.variant == "alpha1.2_cool"].groupby("logL").omega_r.mean().reset_index()
ax[0].plot(s.logL, s.omega_r, "r*--", ms=10, label="Saio prescription (alpha=1.2, cool)")
ax[0].set_xlabel("log L/Lsun")
ax[0].set_ylabel("omega_r  (frequency / Kepler frequency at R)")
ax[0].set_title("Oscillatory convective dipole mode")
ax[0].legend(fontsize=6.5, loc="upper left")
ax[0].set_ylim(0, 1.0)
dd = d[d.logL <= 3.8]
ax[1].axhspan(7, 11, color="0.88")
ax[1].scatter(dd.logL, dd.omega_1O / dd.omega_r, c="k", s=12, label="dLc, all variants")
ax[1].scatter(s.logL, OM1O / s.omega_r, c="r", marker="*", s=80, label="Saio prescription")
ax[1].set_xlabel("log L/Lsun")
ax[1].set_ylabel("P_OCM / P_1O")
ax[1].set_title("Clock test (observed band shaded)")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(ROOT / "results" / "ocm_period_problem.png", dpi=150)
print("saved")
