"""P7 figure: period ratio vs luminosity proxy, refit subsample, with predicted band."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/stage4_p7"
R = pd.read_csv(OUT / "refit.csv"); R = R[~R.edge]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=False)
for a, (ident, g) in zip(ax, R.groupby("ident", sort=False)):
    x = -0.4 * g.W; y = np.log10(g.P_D / g.P_1O)
    a.plot(x, y, ".", ms=2, color="0.6")
    bins = np.linspace(x.min(), x.max(), 9)
    xc = 0.5 * (bins[1:] + bins[:-1]); ym = [np.median(y[(x >= lo) & (x < hi)]) for lo, hi in zip(bins[:-1], bins[1:])]
    a.plot(xc, ym, "ko-", label="median")
    b = np.polyfit(x, y, 1); xx = np.array([x.min(), x.max()])
    a.plot(xx, np.polyval(b, xx), color="#1f4e8c", lw=2, label=f"fit {b[0]:+.3f}")
    x0, y0 = np.median(x), np.median(y)
    for s, ls in [(-0.18, "-"), (-0.08, ":"), (-0.30, ":")]:
        a.plot(xx, y0 + s * (xx - x0), color="#c0562b", ls=ls, lw=1.2, label="P7 prediction -0.18 (range -0.08..-0.30)" if s == -0.18 else None)
    a.axvline(-0.4 * 11.5, color="k", lw=0.6, ls="--")
    a.set_xlabel("-0.4 W_I  (brighter ->)"); a.set_ylabel("log10(P_LSP / P_1O)")
    a.set_title(f"LMC O-rich, 1O identified as ratio {ident.split()[1]}"); a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(OUT / "fig_p7.png", dpi=130)
