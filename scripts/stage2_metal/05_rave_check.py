"""Stage 2 (metallicity effect), step 5: check against RAVE DR6 spectroscopy.

(1) How well do the Gaia-based [M/H] (XGBoost, GSP-Spec strict) agree with
RAVE for LPVs? (2) Does the LSP-[M/H] slope appear with RAVE [M/H] itself?
Writes results/stage2_metal/rave_agreement.csv, rave_slope.csv
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402

spec = importlib.util.spec_from_file_location("t", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)


def agree(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    d = a[m] - b[m]
    return dict(n=int(m.sum()), pearson_r=np.corrcoef(a[m], b[m])[0, 1] if m.sum() > 2 else np.nan,
                median_offset=np.median(d), robust_scatter=1.4826 * np.median(np.abs(d - np.median(d))))


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    rv = pd.read_parquet(ROOT / "data" / "rave.parquet").drop_duplicates("source_id")
    x = pd.read_parquet(ROOT / "data" / "xgboost_mh.parquet")[["source_id", "mh_xgboost"]]
    d = t.prepare(df, "gspspec", True).merge(rv, on="source_id").merge(x, on="source_id", how="left")
    good = (d["snr_med_sparv"] > 20)
    rows = []
    for rcol in ["m_h_cal_madera", "fe_h_gauguin"]:
        for other in ["mh_xgboost", "mh"]:
            for nm, sel in [("all", np.ones(len(d), bool)), ("snr>20", good)]:
                dd = d[sel]
                rows.append(dict(rave=rcol, gaia=("gspspec_strict" if other == "mh" else other), subset=nm,
                                 **agree(dd[rcol].to_numpy(float), dd[other].to_numpy(float))))
    ag = pd.DataFrame(rows)
    p = ROOT / "results" / "stage2_metal"
    ag.to_csv(p / "rave_agreement.csv", index=False)
    print(ag.round(3).to_string(index=False))

    d = d[~d["ell"]]
    rows = []
    for rcol in ["m_h_cal_madera", "fe_h_gauguin"]:
        for nm, sel in [("all", np.ones(len(d), bool)), ("snr>20", (d["snr_med_sparv"] > 20).to_numpy())]:
            dd = d[sel & np.isfinite(d[[rcol, "M_RP", "G", "n_obs"]]).all(axis=1).to_numpy()
                   & (d["M_RP"] < -1).to_numpy() & (d["n_obs"] > 0).to_numpy()]
            X = np.column_stack([np.ones(len(dd)), dd[rcol], dd["M_RP"] + 3, dd["G"] - 10,
                                 np.log10(dd["n_obs"]) - 2.8])
            for flag in ["lsp_dom", "lsp_any"]:
                b, se = logistic_irls(X, dd[flag].astype(float))
                rows.append(dict(rave=rcol, subset=nm, flag=flag, n=len(dd), beta_mh=b[1], se=se[1], z=b[1] / se[1]))
    sl = pd.DataFrame(rows)
    sl.to_csv(p / "rave_slope.csv", index=False)
    print(sl.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
