"""Stage 3 MW vs MC: one summary figure of the [M/H] slope under every split."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = Path(__file__).resolve().parents[2] / "results" / "stage3_mwmc"


def main():
    s = pd.read_csv(R / "split.csv"); r = pd.read_csv(R / "robustness.csv")
    k = pd.read_csv(R / "ks_luminosity.csv"); m = pd.read_csv(R / "mc_xgboost.csv")
    x = s[s.mh_source == "xgboost"]
    B = "MC-matched -3.8..-2.9"
    items = []
    def g(df, **q):
        t = df
        for a, v in q.items():
            t = t[t[a] == v]
        return t.iloc[0]
    for lab, row in [("all (Milky Way)", g(x, band=B, subset="all")),
                     ("thin disc only", g(x, band=B, subset="pop=thin")),
                     ("thick disc only", g(x, band=B, subset="pop=thick")),
                     ("+ kinematic age term", g(x, band=B, subset="with_kin +log_vpec")),
                     ("+ FLAME age term", g(x, band=B, subset="flame +log_age")),
                     ("[M/H] -1.1..-0.3 only", g(x, band=B, subset="-1.1<=mh<-0.3")),
                     ("[M/H] >= -0.3 only", g(x, band=B, subset="mh>=-0.3"))]:
        items.append((lab, row.beta_mh, row.se_mh, "C0"))
    for lab, sub in [("|b|>=30 (no extinction)", "|b|>=30")]:
        t = g(r, test="c_high_latitude", band=B, subset=sub); items.append((lab, t.value, t.se, "C0"))
    t = g(r, test="b_conditioning", band=B, subset="+log_apul+log_ppul+bp_rp")
    items.append(("+ pulsation amp, period, colour", t.value, t.se, "C0"))
    t = g(k, band="Ks -7.2..-6.2 (~MC-matched)", subset="all"); items.append(("2MASS Ks luminosity", t.beta_mh, t.se, "C0"))
    t = g(k, band="Ks < -7.2 (AGB)", subset="all"); items.append(("Ks, above RGB tip (AGB)", t.beta_mh, t.se, "C2"))
    t = g(m, band="AGB -4.5..-3.8", chem="O-rich", cloud="LMC"); items.append(("inside LMC, O-rich AGB", t.beta_within, t.se_within, "C3"))
    t = g(m, band=B, chem="O-rich", cloud="LMC"); items.append(("inside LMC, O-rich below tip", t.beta_within, t.se_within, "C3"))
    # SMC/LMC odds ratio (OGLE-III, PR #9) as an equivalent slope on the XGBoost scale
    lm = g(m, band=B, chem="all", cloud="LMC").mh_median; sm = g(m, band=B, chem="all", cloud="SMC").mh_median
    dmh = sm - lm
    for lab, OR in [("SMC vs LMC, OGLE ② (0.61-0.73)", (0.61, 0.73)), ("SMC vs LMC, OGLE ③ (0.65-0.91)", (0.65, 0.91))]:
        b = [np.log(o) / dmh for o in OR]
        items.append((lab, np.mean(b), abs(b[0] - b[1]) / 2, "C3"))
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    y = np.arange(len(items))[::-1]
    for yi, (lab, v, e, c) in zip(y, items):
        ax.errorbar(v, yi, xerr=e, fmt="o", color=c, capsize=3)
    ax.set_yticks(y); ax.set_yticklabels([i[0] for i in items], fontsize=8)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("LSP slope beta per dex of XGBoost [M/H]  (negative = metal-poor has more LSP)")
    ax.set_title("Milky Way (blue) vs Magellanic Clouds (red), -3.8 < M_RP < -2.9", fontsize=9)
    fig.tight_layout(); fig.savefig(R / "fig_mwmc_summary.png", dpi=150)
    print("dmh SMC-LMC on XGBoost scale:", dmh)


if __name__ == "__main__":
    main()
