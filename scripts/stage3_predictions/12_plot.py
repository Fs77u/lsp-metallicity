"""Figure for P4-P6 (results/stage3_predictions/p4_p6_summary.png)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

R = Path(__file__).resolve().parents[2] / "results" / "stage3_predictions"
p4 = pd.read_csv(R / "p4_scaled_threshold.csv")
p5 = pd.read_csv(R / "p5_rv_ratio.csv")
pd_ = pd.read_csv(R / "p5_p6_posthoc_dust.csv")
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
a = ax[0]
a.axvspan(0.75, 1.15, color="#9fd39f", alpha=0.5, label="P4 pass range")
a.axvspan(0.0, 0.45, color="#f2b5b5", alpha=0.5, label="fail (growth-rate model ~0.07-0.25)")
a.axvspan(1.4, 2.0, color="#f2b5b5", alpha=0.5)
for mh, c in [("xgboost", "#1f77b4"), ("gspspec_strict", "#d62728")]:
    g = p4[p4.mh == mh]
    a.errorbar(g.gamma_cut, g.beta, yerr=g.se, color=c, marker=".", ls="-", label=mh)
a.axhline(0, color="k", lw=0.6)
a.set_xlabel("gamma used to scale the amplitude threshold"); a.set_ylabel("beta = d logit(LSP) / d[M/H]")
a.set_title("P4: where does the metallicity effect vanish?"); a.legend(fontsize=7)
b = ax[1]
x = p5[(p5.mh == "xgboost") & (p5.subset == "all")].iloc[0]
items = [("all (judged)", x.b_ratio, x.se_ratio)]
for lab in ["dust_poor E<0.1", "dusty E>=0.1"]:
    r = pd_[(pd_.mh == "xgboost") & (pd_.subset == lab)].iloc[0]
    items.append((lab + " (post hoc)", r.b_ratio, r.se_ratio))
g = p5[(p5.mh == "gspspec_strict") & (p5.subset == "all")].iloc[0]
items.append(("GSP-Spec strict", g.b_ratio, g.se_ratio))
b.axhspan(-0.15, 0.15, color="#9fd39f", alpha=0.5, label="P5 pass")
b.axhline(0.25, color="#d62728", ls="--", lw=0.8, label="fail line"); b.axhline(-0.25, color="#d62728", ls="--", lw=0.8)
for i, (lab, v, s) in enumerate(items):
    b.errorbar(i, v, yerr=s, marker="o", color="k", capsize=3)
b.set_xticks(range(len(items))); b.set_xticklabels([i[0] for i in items], rotation=20, fontsize=7)
b.set_ylabel("d log10(K_RV / A_G) / d[M/H]"); b.set_title("P5: RV-to-light ratio of the LSP"); b.legend(fontsize=7)
fig.tight_layout(); fig.savefig(R / "p4_p6_summary.png", dpi=150)
