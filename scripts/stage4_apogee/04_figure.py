"""Stage 4 (APOGEE) summary figure."""
import importlib.util
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[2]
sp = importlib.util.spec_from_file_location("an", ROOT / "scripts/stage4_apogee/03_analysis.py")
an = importlib.util.module_from_spec(sp); sp.loader.exec_module(an)
B, O, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
s = pd.read_parquet(ROOT / "data/stage4_apogee_stars.parquet"); b = an.base(s)
x = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)].dropna(subset=["mh_xgboost"])
r = pd.read_csv(ROOT / "results/stage4_apogee/tests.csv").set_index("model")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), dpi=150)
a = ax[0]
a.scatter(x.FE_H, x.mh_xgboost, s=8, color=B, alpha=0.35, lw=0)
lim = [-2.2, 0.6]; a.plot(lim, lim, color=INK2, lw=1, ls="--")
a.set(xlim=lim, ylim=lim, xlabel="APOGEE [Fe/H]", ylabel="Gaia XGBoost [M/H]")
d = x.mh_xgboost - x.FE_H
a.set_title(f"LPVs: XGBoost vs APOGEE (n={len(x)}, r={np.corrcoef(x.FE_H, x.mh_xgboost)[0,1]:.2f}, "
            f"offset {d.median():+.2f})", fontsize=9, color=INK)
a = ax[1]
items = [("beta [Fe/H] APOGEE (all)", r.loc["T1 main FE_H", "FE_H"], r.loc["T1 main FE_H", "FE_H_se"], B),
         ("beta [Fe/H] APOGEE (same stars)", r.loc["T1 same stars FE_H (xgb subset)", "FE_H"], r.loc["T1 same stars FE_H (xgb subset)", "FE_H_se"], B),
         ("beta XGBoost (same stars)", r.loc["T1 same stars XGBoost", "mh_xgboost"], r.loc["T1 same stars XGBoost", "mh_xgboost_se"], O),
         ("b_O  [O/Fe]", r.loc["T2 main", "O_FE"], r.loc["T2 main", "O_FE_se"], INK2),
         ("b_Mg [Mg/Fe]", r.loc["T2 main", "MG_FE"], r.loc["T2 main", "MG_FE_se"], INK2),
         ("Delta = b_O - b_Mg", r.loc["T2 main", "Delta"], r.loc["T2 main", "Delta_se"], INK)]
for i, (lab, v, e, c) in enumerate(items[::-1]):
    a.errorbar(v, i, xerr=2 * e, fmt="o", color=c, ms=7, lw=2, capsize=0)
a.set_yticks(range(len(items))); a.set_yticklabels([t[0] for t in items[::-1]], fontsize=9)
bfe = r.loc["T2 main", "FE_H"]
a.axvspan(1.5 * bfe, 0.3 * bfe, ymin=0, ymax=1 / len(items), color=B, alpha=0.15)
a.text(1.5 * bfe, -0.42, "P9 predicted", fontsize=8, color=INK2)
a.axvline(0, color=INK2, lw=1)
a.set_xlabel("logit coefficient per dex (error bars = 2 sigma)")
a.set_title("LSP occurrence at fixed M_Ks (APOGEE x Gaia DR4 LPV)", fontsize=9, color=INK)
for a in ax:
    for sp_ in ["top", "right"]: a.spines[sp_].set_visible(False)
    a.grid(alpha=0.2)
fig.tight_layout()
out = ROOT / "results/stage4_apogee/fig_apogee_summary.png"; fig.savefig(out); print(out)
