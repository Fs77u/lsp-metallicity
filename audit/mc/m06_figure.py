"""Figure for the MC tension test: SMC/LMC odds ratios versus the prediction from the APOGEE slope."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parent / "results"
T = pd.read_csv(R / "m04_tension.csv")
P = json.load(open(R / "m05_posthoc.json"))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5.2), gridspec_kw=dict(width_ratios=[1.15, 1]))
t = T[(T.Delta == 0.45)].reset_index(drop=True)
lab = {"T1_main (Gaia, same definition)": "T1 Gaia DR4, same LSP definition (main)",
       "T1w_main (APOGEE luminosity weights)": "T1w  + APOGEE luminosity weights",
       "T1n_main (+log n_obs)": "T1n  + number of epochs",
       "T1b (bright half)": "T1b  bright half of band",
       "T2 (OGLE, pulsation amplitude matched)": "T2 OGLE, matched pulsation amplitude (main)",
       "T2d (vs LMC degraded to SMC noise)": "T2d  vs LMC degraded to SMC noise",
       "T2g (LSP largest variation)": "T2g  LSP = largest variation",
       "T2q (quiet-star correction, +-15% k as 1 sigma)": "T2q  quiet-star correction (+-15% k)"}
t = t[t.test.isin(lab)].reset_index(drop=True)
y = np.arange(len(t))[::-1]
lo_p, hi_p = 0.36 * 0.30, 0.36 * 0.55
a1.axvspan(np.exp(lo_p - 0.065), np.exp(hi_p + 0.065), color="#4c9be8", alpha=0.25, label="prediction from APOGEE slope\n(Delta[Fe/H] = 0.30-0.55, +-1 sigma)")
a1.axvline(1, color="k", lw=0.8, ls=":")
for yi, (_, r) in zip(y, t.iterrows()):
    main = r.test.startswith(("T1_main", "T2 (OGLE"))
    a1.errorbar(np.exp(r.lnOR_obs), yi, xerr=[[np.exp(r.lnOR_obs) - np.exp(r.lnOR_obs - r.se_obs)], [np.exp(r.lnOR_obs + r.se_obs) - np.exp(r.lnOR_obs)]],
                fmt="o" if main else "s", ms=7 if main else 5, color="#c0392b" if main else "#7f8c8d", capsize=3)
a1.set_yticks(y, [lab[s] for s in t.test], fontsize=8.5)
a1.set_xscale("log"); a1.set_xlim(0.4, 1.6)
a1.set_xlabel("SMC/LMC odds ratio of LSP (O-rich, just below the RGB tip)")
a1.set_title("Pre-registered tests (red = primary)", fontsize=10)
a1.legend(fontsize=8, loc="lower left")
g = pd.DataFrame(P["gaia_per_band"]); o = pd.DataFrame(P["ogle_per_bin_ampmatched"])
gm = [np.mean([float(v) for v in s.split("..")]) for s in g.band]
om = [np.mean([float(v) for v in s.split("..")]) for s in o.bin]
a2.errorbar(gm, np.exp(g.lnOR), yerr=[np.exp(g.lnOR) - np.exp(g.lnOR - g.se), np.exp(g.lnOR + g.se) - np.exp(g.lnOR)], fmt="o-", color="#8e44ad", capsize=3, label="Gaia DR4, paper's LSP definition (vs M_RP)")
a2.errorbar(om, np.exp(o.lnOR), yerr=[np.exp(o.lnOR) - np.exp(o.lnOR - o.se), np.exp(o.lnOR + o.se) - np.exp(o.lnOR)], fmt="s-", color="#16a085", capsize=3, label="OGLE-III, matched pulsation amplitude (vs M_I)")
a2.axhspan(np.exp(lo_p - 0.065), np.exp(hi_p + 0.065), color="#4c9be8", alpha=0.25)
a2.axhline(1, color="k", lw=0.8, ls=":"); a2.axvline(-4.05, color="gray", lw=0.8, ls="--"); a2.text(-3.98, 3.1, "RGB tip (I)", fontsize=8, color="gray")
a2.set_yscale("log"); a2.set_ylim(0.3, 3.5); a2.invert_xaxis()
a2.set_xlabel("absolute magnitude (brighter to the left)"); a2.set_ylabel("SMC/LMC odds ratio")
a2.set_title("Post-hoc: depends on luminosity and LSP definition", fontsize=10)
a2.legend(fontsize=8, loc="lower left")
fig.tight_layout()
fig.savefig(Path(__file__).resolve().parent / "fig_mc_tension.png", dpi=150)
