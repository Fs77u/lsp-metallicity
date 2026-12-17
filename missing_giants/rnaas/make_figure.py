"""RNAAS figure: (a) upper-RGB fraction vs [M/H], all vs quiet; (b) onset magnitudes; (c) open-cluster offsets."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

R = Path(__file__).resolve().parents[1] / "results"
RA = R / "allsky_highbin"
fr = pd.read_csv(RA / "fractions.csv")
t2 = pd.read_csv(RA / "t2_onset.csv")
s = json.load(open(RA / "summary.json"))
t3 = pd.read_csv(R / "t3_clusters.csv")
j = json.load(open(R / "t3_summary.json"))
plt.rcParams.update({"font.size": 8})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
x = fr[fr.dmax == 2000]
mid = x.mbin.astype(float) + 0.05
ax[0].plot(mid, x.f_U, "-o", c="#d95f02", ms=3, label="all")
ax[0].plot(mid, x.f_U_quiet, "--s", c="#1b7837", mfc="white", ms=3, label="quiet ($r<1.5$)")
ax[0].set_xlabel("XP [M/H] bin (last: $\\geq$0.4)")
ax[0].set_ylabel("upper-RGB fraction $f_U$ ($d<2$ kpc)")
ax[0].legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.08))
ax[0].text(0.03, 0.04, "(a)", transform=ax[0].transAxes)
ok = t2.dc_mid > -4.0
ax[1].errorbar(t2.dc_mid[ok], t2.R[ok], yerr=t2.R_err[ok], fmt="o-", c="#d95f02", ms=3, lw=1, label="LF ratio, [M/H]$\\geq$0.4 / solar")
ax[1].plot(t2.dc_mid[ok], t2.var_frac_ref[ok], "s-", c="#444", ms=3, lw=1, label="variable fraction (solar)")
ax[1].axvline(s["T2_dc_def"], c="#d95f02", lw=0.8, ls=":")
ax[1].axvline(s["T2_dc_var"], c="#444", lw=0.8, ls=":")
ax[1].set_xlim(-4.0, 2)
ax[1].set_ylim(0, 1.5)
ax[1].set_xlabel("$\\Delta c$ (mag; $<0$ = above the clump)")
ax[1].legend(frameon=False, fontsize=6.5, loc="upper left")
ax[1].text(0.9, 0.04, "(b)", transform=ax[1].transAxes)
t3 = t3[t3.n_U > 0]
ax[2].scatter(t3.m_cl, t3.dU, s=4 + 3 * t3.n_U, c="#7570b3", alpha=0.5, lw=0)
ax[2].axhline(0, c="k", lw=0.6)
ax[2].axhline(-0.1, c="r", ls=":", lw=0.8)
ax[2].axvline(-0.1, c="grey", ls=":", lw=0.6)
ax[2].set_ylim(-0.7, 0.7)
ax[2].set_xlabel("cluster [M/H] (clump + lower RGB)")
ax[2].set_ylabel("upper-RGB member $-$ cluster")
ax[2].text(0.03, 0.04, f"(c) $\\delta_U={j['dU']:+.3f}\\pm{j['dU_err']:.3f}$", transform=ax[2].transAxes)
for a in ax:
    a.grid(alpha=0.25)
plt.tight_layout(w_pad=0.6)
plt.savefig(Path(__file__).parent / "fig1.pdf")
plt.savefig(Path(__file__).parent / "fig1.png", dpi=200)
