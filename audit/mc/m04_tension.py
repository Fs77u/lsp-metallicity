"""MC tension test, step 4: compare SMC/LMC odds ratios with the Galactic slopes (pre-registered z and verdict).

z = (lnOR_obs - lnOR_pred) / sqrt(se_obs^2 + (Delta*se_beta)^2), lnOR_pred = -beta*Delta.
beta_MC = -lnOR_obs/Delta (pure-metallicity slope implied by the Clouds), 95% interval from se_obs only.
Writes audit/mc/results/m04_tension.csv and m04_verdict.json
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parent / "results"
G = json.load(open(R / "m01_galactic.json"))
T1 = json.load(open(R / "m02_gaia.json"))
T2 = json.load(open(R / "m03_ogle.json"))
APOGEE = (-0.36, 0.12)          # paper headline (reproduced by the audit: -0.3592 +- 0.1145)
DELTAS = (0.30, 0.45, 0.55)

obs = {
    "T1_main (Gaia, same definition)": (T1["T1_main"]["lnOR"], T1["T1_main"]["se"]),
    "T1w_main (APOGEE luminosity weights)": (T1["T1w_main"]["lnOR"], T1["T1w_main"]["se"]),
    "T1n_main (+log n_obs)": (T1["T1n_main"]["lnOR"], T1["T1n_main"]["se"]),
    "T1b (bright half)": (T1["T1_bright_half"]["lnOR"], T1["T1_bright_half"]["se"]),
    "T1 agb_low (reference)": (T1["T1_agb_low"]["lnOR"], T1["T1_agb_low"]["se"]),
    "T2 (OGLE, pulsation amplitude matched)": (T2["T2_det_ampmatched"]["lnOR"], T2["T2_det_ampmatched"]["se"]),
    "T2d (vs LMC degraded to SMC noise)": (T2["T2d_det_ampmatched_vs_degraded"]["lnOR"], T2["T2d_det_ampmatched_vs_degraded"]["se"]),
    "T2g (LSP largest variation)": (T2["T2g_dominant_ampmatched"]["lnOR"], T2["T2g_dominant_ampmatched"]["se"]),
    "T2q (quiet-star correction, stat only)": (T2["T2q_quiet"]["k_puls"]["ln"], T2["T2q_quiet"]["k_puls"]["se_stat"]),
    "T2q (quiet-star correction, +-15% k as 1 sigma)": (T2["T2q_quiet"]["k_puls"]["ln"],
                                                        float(np.hypot(T2["T2q_quiet"]["k_puls"]["se_stat"], T2["T2q_quiet"]["se_sys_k15"]))),
}
rows = []
for name, (l, s) in obs.items():
    for D in DELTAS:
        pred = -APOGEE[0] * D
        sp = D * APOGEE[1]
        rows.append(dict(test=name, ref="APOGEE -0.36+-0.12", Delta=D, lnOR_obs=l, se_obs=s, OR_obs=np.exp(l), lnOR_pred=pred,
                         OR_pred=np.exp(pred), z=(l - pred) / np.hypot(s, sp), beta_MC=-l / D,
                         beta_MC_lo95=-(l + 1.96 * s) / D, beta_MC_hi95=-(l - 1.96 * s) / D, power_sigma=pred / s))
# S1: same ruler (XGBoost) for Gaia T1 bands
for band in ("main", "bright_half", "agb_low"):
    med = T1[f"xgb_median_{band}"]
    D = med["LMC"] - med["SMC"]
    b, sb = G[f"xgb_{band}"]["beta"], G[f"xgb_{band}"]["se"]
    l, s = T1[f"T1_{band}"]["lnOR"], T1[f"T1_{band}"]["se"]
    pred = -b * D
    rows.append(dict(test=f"S1 {band} (XGBoost ruler)", ref=f"MW XGB {b:.2f}+-{sb:.2f}", Delta=D, lnOR_obs=l, se_obs=s,
                     OR_obs=np.exp(l), lnOR_pred=pred, OR_pred=np.exp(pred), z=(l - pred) / np.hypot(s, D * sb),
                     beta_MC=-l / D, beta_MC_lo95=-(l + 1.96 * s) / D, beta_MC_hi95=-(l - 1.96 * s) / D, power_sigma=pred / s))
T = pd.DataFrame(rows)
T.to_csv(R / "m04_tension.csv", index=False)


def zs(name):
    return T[(T.test == name) & (T.ref.str.startswith("APOGEE"))].set_index("Delta").z


z1, z2 = zs("T1_main (Gaia, same definition)"), zs("T2 (OGLE, pulsation amplitude matched)")
if (z1.abs() < 2).all() and (z2.abs() < 2).all():
    verdict = "consistent"
elif z1[0.45] <= -2 and z2[0.45] <= -2:
    verdict = "tension"
else:
    verdict = "mixed"
V = dict(verdict=verdict, z_T1=z1.to_dict(), z_T2=z2.to_dict())
json.dump(V, open(R / "m04_verdict.json", "w"), indent=1)
with pd.option_context("display.width", 250, "display.max_columns", 20, "display.max_colwidth", 50):
    print(T.round(3).to_string(index=False))
print(V)
