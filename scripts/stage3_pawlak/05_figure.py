"""Summary figure for the Pawlak+2023 / asteroseismic-mass check."""
from pathlib import Path
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "stage3_pawlak"))
OUT = ROOT / "results" / "stage3_pawlak"


def main():
    import importlib
    ak = importlib.import_module("04_apokasc_mass")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

    # (a) Pawlak's comparison on the same stars, only the metallicity scale changes
    r = pd.read_csv(OUT / "pawlak_swap.csv")
    r = r[r["sample"].str.startswith("common")]
    lab = {"DR3 GSP-Phot (Pawlak)": "Gaia DR3 GSP-Phot\n(Pawlak+2023)",
           "DR3 GSP-Spec, no flag cut": "DR3 GSP-Spec\n(no flag cut)",
           "DR4 GSP-Spec strict flags": "DR4 GSP-Spec\n(strict flags)",
           "XGBoost (ours)": "XGBoost\n(APOGEE-trained)"}
    r = r[r.scale.isin(lab)]
    y = np.arange(len(r))
    col = ["#c0392b" if v > 0 else "#2471a3" for v in r.d_ctrl]
    ax[0].barh(y, r.d_ctrl, xerr=2 * r.d_ctrl_se, color=col)
    ax[0].set_yticks(y, [lab[s] for s in r.scale])
    ax[0].axvline(0, color="k", lw=0.8)
    ax[0].set_xlabel("[M/H] of LSP stars − matched control [dex]")
    ax[0].set_title("(a) Pawlak+2023 method, same stars:\nonly the metallicity scale changes")
    ax[0].invert_yaxis()

    # (b) scales vs APOGEE for Kepler-field LPVs
    a = ak.load()
    p = pd.read_parquet(ROOT / "data" / "pawlak_dr3.parquet")[["source_id", "mh_gspphot_dr3"]]
    s = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet")[["source_id", "mh_xgboost"]]
    x = a[a.is_lpv].merge(p, on="source_id").merge(s, on="source_id")
    for c, m, l in [("mh_xgboost", "o", "XGBoost"), ("mh_gspphot_dr3", "s", "DR3 GSP-Phot")]:
        v = x[np.isfinite(x[c])]
        rr = np.corrcoef(v.mh, v[c])[0, 1]
        ax[1].scatter(v.mh, v[c], s=12, marker=m, alpha=0.7, label=f"{l} (n={len(v)}, r={rr:.2f})")
    ax[1].plot([-1.5, 0.5], [-1.5, 0.5], "k--", lw=0.8)
    ax[1].set_xlabel("APOGEE DR17 [M/H]")
    ax[1].set_ylabel("Gaia-based [M/H]")
    ax[1].set_title("(b) Kepler-field LPVs: which Gaia scale\nfollows APOGEE?")
    ax[1].legend(fontsize=8)

    # (c) APOKASC logit coefficient of [M/H] with / without mass
    q = pd.read_csv(OUT / "apokasc_logit.csv")
    q = q[q.b_mh.notna() & ~q.model.str.contains("O_FE")]
    names = {"mh+logL+logL2": "L", "mh+logM_sg+logL+logL2": "L + mass",
             "mh+logL+logL2+logT": "L + Teff", "mh+logM_sg+logL+logL2+logT": "L + Teff + mass"}
    for i, (smp, mk) in enumerate([("LPVs only, logL>2.6", "o"), ("all giants logL>2.6 (non-LPV = no LSP)", "s")]):
        g = q[q["sample"] == smp]
        yy = np.arange(len(g)) + 0.2 * i
        ax[2].errorbar(g.b_mh, yy, xerr=g.se_mh, fmt=mk, label=smp.split(",")[0].split(" (")[0])
        ax[2].set_yticks(np.arange(len(g)), [names[m] for m in g.model])
    ax[2].axvline(0, color="k", lw=0.8)
    ax[2].set_xlabel("coef. of APOGEE [M/H] (<0: low Z, more LSP)")
    ax[2].set_title("(c) Kepler field, held fixed:\n(mass from nu_max + Gaia L)")
    ax[2].invert_yaxis()
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_pawlak_apokasc.png", dpi=130)
    print("wrote", OUT / "fig_pawlak_apokasc.png")


if __name__ == "__main__":
    main()
