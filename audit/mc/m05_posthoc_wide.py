"""POST-HOC (not pre-registered): SMC/LMC odds ratio over the whole luminosity range of the APOGEE sample.

The pre-registered test used the band just below the RGB tip. The APOGEE headline slope uses all stars with
M_Ks < -4.5, which include AGB stars above the tip. Here: Gaia T1 definition, O-rich, M_RP < -2.9,
(a) unweighted with 0.1-mag bins, (b) each Cloud reweighted to the APOGEE sample's M_RP distribution.
Also OGLE detection at matched pulsation amplitude in every PR #9 bin (per-bin lnOR).
Writes audit/mc/results/m05_posthoc.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from m02_gaia import load, fit  # noqa: E402
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

PF = Path("/mnt/project-files")
d, _ = load()
s3 = pd.read_parquet(PF / "stage3_agb" / "stage3_stars.parquet", columns=["source_id", "M_RP"])
ap = base_cuts(pd.read_parquet(PF / "stage4_apogee" / "stage4_apogee_stars.parquet")).merge(s3, on="source_id")
out = {"apogee_MRP_quantiles": ap.M_RP.quantile([0.05, 0.16, 0.5, 0.84, 0.95]).to_dict()}
lo, hi = -6.5, -2.9
b = d[(d.M_RP > lo) & (d.M_RP < hi)].copy()
out["wide_unweighted"] = fit(b, lo)
edges = np.arange(lo, hi + 1e-9, 0.1)
apm = ap.M_RP[(ap.M_RP > lo) & (ap.M_RP < hi)].to_numpy()
ha = np.histogram(apm, edges)[0] / len(apm)
k = np.clip(np.digitize(b.M_RP, edges) - 1, 0, len(ha) - 1)
w = np.zeros(len(b))
for c in (0.0, 1.0):
    m = (b.smc == c).to_numpy()
    hc = np.bincount(k[m], minlength=len(ha)) / m.sum()
    w[m] = np.where(hc[k[m]] > 0, ha[k[m]] / hc[k[m]], 0)
keep = w > 0
out["wide_apogee_weighted"] = fit(b[keep], lo, weights=w[keep])
out["apogee_frac_in_range"] = float(len(apm) / len(ap))
# per 0.4-mag band, Gaia
rows = []
for a0 in np.arange(-6.5, -2.9, 0.4):
    bb = d[(d.M_RP > a0) & (d.M_RP < min(a0 + 0.4, -2.9))]
    if (bb.smc == 1).sum() >= 30:
        r = fit(bb, a0)
        rows.append(dict(band=f"{a0:.1f}..{min(a0 + 0.4, -2.9):.1f}", **r))
out["gaia_per_band"] = rows
# OGLE per bin at matched pulsation amplitude
SH = PF / "stage3_mc"
BINS = [-6.0, -4.6, -4.05, -3.7, -3.4, -3.1]
L, S = [pd.read_csv(SH / f"detect_{g}.csv.gz") for g in ("lmc", "smc")]
orow = []
for i in range(len(BINS) - 1):
    parts = []
    for D, sm in ((L, 0.0), (S, 1.0)):
        x = D[(D.sp == "O") & ~D.ell_flag & (D.MI > BINS[i]) & (D.MI <= BINS[i + 1]) & (D.A_main > 0)].copy()
        x["smc"], x["la"], x["y"] = sm, np.log10(x.A_main), x.det.astype(float)
        parts.append(x)
    x = pd.concat(parts)
    X, names, _ = design(x, ["smc", "la"], bins=None)
    r = fit_logit(X, x.y.to_numpy(), names)
    bb, se = r.coef("smc")
    orow.append(dict(bin=f"{BINS[i]}..{BINS[i + 1]}", n_lmc=int((x.smc == 0).sum()), n_smc=int(x.smc.sum()), lnOR=bb, se=se, OR=float(np.exp(bb))))
out["ogle_per_bin_ampmatched"] = orow
json.dump(out, open(HERE / "results" / "m05_posthoc.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
