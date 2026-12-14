"""Summary figure: |phi| density for N=7-9 from OGLE catalogue periods, OGLE refit periods, Gaia DR4."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "stage2_ratio"
bins = np.arange(0, 0.501, 0.025)


def dens(phi):
    a = np.abs(phi)
    h, _ = np.histogram(a, bins)
    far = ((a >= .2) & (a < .5)).sum() / .3
    return h / np.diff(bins) / far


R = pd.read_csv(OUT / "refit_all.csv")
L = R[R.galaxy == "lmc"]
c = (L.r_cat - L.N_cat)[L.N_cat.between(7, 9)]
f = L.phi_fit[L.N_fit.between(7, 9)]
G = pd.read_parquet(ROOT / "data" / "dr4_ratios.parquet") if (ROOT / "data" / "dr4_ratios.parquet").exists() else None
fig, ax = plt.subplots(figsize=(7, 4.2))
x = 0.5 * (bins[1:] + bins[:-1])
ax.step(x, dens(c), where="mid", color="#c0392b", lw=2, label=f"OGLE-III catalogue periods (LMC, {len(c)})")
ax.step(x, dens(f), where="mid", color="#2c3e50", lw=2, label=f"same light curves, refitted ({len(f)})")
if G is not None:
    g = G.phi[(G.sr < 0.1) & G.N.between(7, 9)]
    ax.step(x, dens(g), where="mid", color="#7f8c8d", lw=1.5, ls="--", label=f"Gaia DR4, sigma_r<0.1 ({len(g)})")
ax.axhline(1, color="k", lw=0.5)
ax.set_xlabel("|P_LSP / P_puls - nearest integer|   (N = 7-9)")
ax.set_ylabel("density relative to 0.2-0.5")
ax.set_title("Integer-ratio excess appears only in catalogue periods")
ax.legend(frameon=False, fontsize=9)
fig.tight_layout()
fig.savefig(OUT / "fig_integer_ratio_summary.png", dpi=130)
