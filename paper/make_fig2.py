"""Fig. 2 (v3): XP vs APOGEE for DR4 LPVs, XP-APOGEE offset vs J-Ks, and APOGEE logit coefficients.
Replaces the stage-4 figure, whose right panel carried an internal label. Usage: python paper/make_fig2.py DR17_FRESH"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "audit"))
from auditlib.sample import base_cuts  # noqa: E402
B, O, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
s = pd.read_parquet(sys.argv[1]); A = base_cuts(s[s.score_lpv >= 3]); x = A.dropna(subset=["mh_xgboost"]).copy()
x["d"] = x.mh_xgboost.astype(float) - x.FE_H; x["JK"] = x.J - x.K
r = pd.read_csv(ROOT / "results/stage4_apogee/tests.csv").set_index("model")
fig, ax = plt.subplots(1, 3, figsize=(12, 3.9), dpi=200, gridspec_kw={"width_ratios": [1, 1, 1.35]})
a = ax[0]; a.scatter(x.FE_H, x.mh_xgboost, s=5, color=B, alpha=0.35, lw=0)
lim = [-2.2, 0.6]; a.plot(lim, lim, color=INK2, lw=1, ls="--")
a.set(xlim=lim, ylim=lim, xlabel="APOGEE [Fe/H]", ylabel="Gaia XP (XGBoost) [M/H]")
a.set_title(f"(a) n={len(x)}, r={np.corrcoef(x.FE_H, x.mh_xgboost)[0, 1]:.2f}, median offset {x.d.median():+.2f}", fontsize=8)
a = ax[1]; e = np.arange(0.8, 2.01, 0.1); c = pd.cut(x.JK, e); g = x.groupby(c, observed=True).d
mid = [iv.mid for iv in g.median().index]
a.errorbar(mid, g.median(), yerr=1.2533 * g.std() / np.sqrt(g.size()), fmt="o", color=B, ms=4, capsize=2)
for m_, n_ in zip(mid, g.size()): a.annotate(str(n_), (m_, 0.17), fontsize=6, ha="center", color=INK2)
a.axhline(0, color=INK2, lw=0.8); a.set(xlabel="$J-K_s$ (APOGEE, observed)", ylabel="XP $-$ APOGEE (median)", ylim=(-0.2, 0.2))
a.set_title("(b) offset vs colour (numbers: stars per bin)", fontsize=8)
a = ax[2]
items = [("[Fe/H] APOGEE, all stars", r.loc["T1 main FE_H", "FE_H"], r.loc["T1 main FE_H", "FE_H_se"], B),
         ("[Fe/H] APOGEE, stars with XP", r.loc["T1 same stars FE_H (xgb subset)", "FE_H"], r.loc["T1 same stars FE_H (xgb subset)", "FE_H_se"], B),
         ("[M/H] XP, same stars", r.loc["T1 same stars XGBoost", "mh_xgboost"], r.loc["T1 same stars XGBoost", "mh_xgboost_se"], O),
         ("$b_\\mathrm{O}$ [O/Fe] (App. E)", r.loc["T2 main", "O_FE"], r.loc["T2 main", "O_FE_se"], INK2),
         ("$b_\\mathrm{Mg}$ [Mg/Fe] (App. E)", r.loc["T2 main", "MG_FE"], r.loc["T2 main", "MG_FE_se"], INK2),
         ("$b_\\mathrm{O}-b_\\mathrm{Mg}$ (App. E)", r.loc["T2 main", "Delta"], r.loc["T2 main", "Delta_se"], INK)]
for i, (lab, v, e_, col) in enumerate(items[::-1]):
    a.errorbar(v, i, xerr=2 * e_, fmt="o", color=col, ms=5, lw=1.5)
a.set_yticks(range(len(items))); a.set_yticklabels([t[0] for t in items[::-1]], fontsize=7)
bfe = r.loc["T2 main", "FE_H"]
a.axvspan(1.5 * bfe, 0.3 * bfe, ymin=0, ymax=1 / len(items), color=B, alpha=0.15)
a.text(1.5 * bfe, -0.45, "oxygen-cooling prediction", fontsize=6.5, color=INK2)
a.axvline(0, color=INK2, lw=0.8); a.set_xlabel("logit coefficient per dex (error bars $2\\sigma$)", fontsize=8)
a.set_title("(c) LSP incidence at fixed $M_{K_s}$, APOGEE", fontsize=8)
for a in ax:
    for sp_ in ["top", "right"]: a.spines[sp_].set_visible(False)
fig.tight_layout(); fig.savefig(ROOT / "paper/figures/fig2_apogee.png")
X = np.column_stack([np.ones(len(x)), x.JK]); b, *_ = np.linalg.lstsq(X, x.d, rcond=None)
res = x.d - X @ b; se = np.sqrt(np.linalg.inv(X.T @ X)[1, 1] * res.var())
print(f"n={len(x)} r={np.corrcoef(x.FE_H, x.mh_xgboost)[0,1]:.3f} median offset={x.d.median():+.3f} robust scatter={1.4826*np.median(np.abs(x.d-x.d.median())):.3f} slope vs JK={b[1]:+.3f}+-{se:.3f}")
