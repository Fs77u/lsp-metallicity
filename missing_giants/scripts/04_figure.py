"""Missing giants: summary figure (T1 fractions, T2 onsets, T3 clusters)."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "missing_giants" / "results"
RA = R / "allsky_highbin"  # top bin all-sky (02b); T3 from the main results
EN = {"クセ説支持": "bias supported", "クセ説不支持": "bias NOT supported", "クセ説と整合": "consistent with bias",
      "灰色": "grey", "判定不能": "undecidable"}


def main(out=R / "fig_missing_giants.png"):
    fr = pd.read_csv(RA / "fractions.csv")
    fr = fr[fr.dmax < 4000]
    t2 = pd.read_csv(RA / "t2_onset.csv")
    s = json.load(open(RA / "summary.json"))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for dmax, col in ((1000, "#1b9e77"), (2000, "#d95f02")):
        x = fr[fr.dmax == dmax]
        mid = x.mbin.astype(float) + 0.05
        ax[0].plot(mid, x.f_U, "-o", color=col, label=f"all, d<{dmax // 1000} kpc")
        ax[0].plot(mid, x.f_U_quiet, "--s", color=col, mfc="white", label=f"quiet (r<1.5), d<{dmax // 1000} kpc")
    ax[0].set_xlabel("XGBoost [M/H] bin (last = >=0.4)")
    ax[0].set_ylabel("upper-RGB fraction f_U")
    ax[0].set_title(f"T1: D_all={s['T1_main']['D_all']:.2f}, D_quiet={s['T1_main']['D_q']:.2f} (2 kpc)")
    ax[0].legend(fontsize=7)
    ax[1].errorbar(t2.dc_mid, t2.R, yerr=t2.R_err, fmt="o-", color="#d95f02", label="LF ratio  [M/H]>=0.4 / solar")
    ax[1].plot(t2.dc_mid, t2.var_frac_ref, "s-", color="#444", label="variable fraction (solar bin)")
    ax[1].axhline(0.7, ls=":", c="#d95f02")
    ax[1].axhline(0.2, ls=":", c="#444")
    for v, c in ((s["T2_dc_var"], "#444"), (s["T2_dc_def"], "#d95f02")):
        if v == v:
            ax[1].axvline(v, c=c, lw=1)
    ax[1].set_xlim(-3.5, 2)
    ax[1].set_ylim(0, 1.6)
    ax[1].set_xlabel("Δc = c − c_RC  (negative = brighter than the clump)")
    ax[1].set_title(f"T2: variability onset {s['T2_dc_var']:+.2f}, deficit onset {s['T2_dc_def']:+.2f} ({EN[s['T2_verdict']]})", fontsize=9)
    ax[1].legend(fontsize=7)
    f3 = R / "t3_clusters.csv"
    if f3.exists():
        t3 = pd.read_csv(f3)
        t3 = t3[t3.n_U > 0]
        ax[2].scatter(t3.m_cl, t3.dU, s=8 + 6 * t3.n_U, c="#7570b3", alpha=0.6)
        ax[2].axhline(0, c="k", lw=0.8)
        ax[2].axhline(-0.1, c="r", ls=":", lw=0.8)
        ax[2].axvline(-0.1, c="grey", ls=":", lw=0.8)
        j = json.load(open(R / "t3_summary.json"))
        ax[2].set_title(f"T3: δ_U={j.get('dU', np.nan):+.3f}±{j.get('dU_err', np.nan):.3f} ({EN[j['verdict']]})")
    ax[2].set_xlabel("cluster [M/H] (clump + lower RGB members)")
    ax[2].set_ylabel("upper-RGB members minus cluster [M/H]")
    for a in ax:
        a.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(out, dpi=130)
    print(out)


if __name__ == "__main__":
    main()
