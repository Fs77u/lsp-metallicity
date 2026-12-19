"""Diagnostic figure: circular fraction vs period by metallicity, and eccentricity significance."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import circ

ROOT = Path(__file__).resolve().parents[1]
df = pd.read_parquet(ROOT / "data" / "orbits.parquet")
b = circ.base_sample(df)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
pb = np.geomspace(1, 40, 12); pc = np.sqrt(pb[1:] * pb[:-1])
cols = ["#1f4e9c", "#5b8fd6", "#999999", "#e08a3c", "#b3261e"]
mbins = [-1.5, -0.5, -0.25, 0, 0.2, 0.6]
for k, (s, title) in enumerate([("gspspec", "A: GSP-Spec (RVS)"), ("xgboost", "B: XGBoost (XP)")]):
    d = circ.with_system(b, s, relaxed=(s == "gspspec"))
    for j in range(5):
        m = d[d.mh.between(mbins[j], mbins[j + 1])]
        f = m.groupby(pd.cut(m.period, pb), observed=False).circ.mean().values
        ax[k].plot(pc, f, "o-", color=cols[j], label=f"[M/H] {mbins[j]:+.2f}..{mbins[j+1]:+.2f} (N={len(m)})")
    ax[k].set_xscale("log"); ax[k].set_xlabel("orbital period [d]"); ax[k].set_ylabel("fraction with e < 0.05")
    ax[k].set_title(title); ax[k].set_ylim(0, 0.6); ax[k].legend(fontsize=7)
d = circ.with_system(b, "xgboost")
d = d[d.eccentricity_error > 0]
z = (d.eccentricity / d.eccentricity_error)
for lo, hi, c in [(1, 4, "#1f4e9c"), (4, 8, "#e08a3c"), (20, 40, "#b3261e")]:
    zz = z[d.period.between(lo, hi)]
    ax[2].hist(zz.clip(upper=15), bins=60, range=(0, 15), density=True, histtype="step", color=c, label=f"{lo}-{hi} d (N={len(zz)})")
x = np.linspace(0, 15, 300)
ax[2].plot(x, x * np.exp(-x ** 2 / 2), "k--", label="expected if circular (Rayleigh)")
ax[2].set_xlabel("e / sigma_e (catalogue)"); ax[2].set_title("Short-period orbits are not consistent with e=0"); ax[2].legend(fontsize=7)
fig.tight_layout(); fig.savefig(ROOT / "results" / "fig_circularization.png", dpi=130)
print("saved")
