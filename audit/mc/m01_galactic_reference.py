"""MC tension test, step 1: Galactic reference slopes in the Magellanic-Cloud luminosity bands (pre-registered, audit/mc/PREREGISTRATION.md).

APOGEE: audit base_cuts on stage4_apogee_stars.parquet; M_RP joined from stage3_stars.parquet.
XGBoost: stage3_stars.parquet (score>=3 already), not ELL, not MC, not bulge, parallax/error>5.
Model: logit(lsp_dom) ~ 0.1-mag M_RP bins + metallicity [+ log10 dominant amplitude].
Writes audit/mc/results/m01_galactic.json and the APOGEE M_RP values in the main band (for weighting).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

PF = Path("/mnt/project-files")
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
BANDS = {"main": (-3.8, -2.9), "bright_half": (-3.8, -3.35), "agb_low": (-4.5, -3.8)}


def bins01(v, lo):
    return np.floor((v - lo) / 0.1).astype(int)


def fit_band(d, met, band, extra=()):
    lo, hi = BANDS[band]
    dd = d[(d.M_RP > lo) & (d.M_RP < hi)].dropna(subset=[met, *extra])
    lab = np.unique(bins01(dd.M_RP.to_numpy(), lo), return_inverse=True)[1]
    X, names, _ = design(dd, [met, *extra], bins=lab)
    r = fit_logit(X, dd.y.to_numpy(float), names)
    b, se = r.coef(met)
    return dict(n=len(dd), n_lsp=int(dd.y.sum()), beta=b, se=se, converged=bool(r.converged))


def main():
    s3 = pd.read_parquet(PF / "stage3_agb" / "stage3_stars.parquet")
    ap = base_cuts(pd.read_parquet(PF / "stage4_apogee" / "stage4_apogee_stars.parquet"))
    ap = ap.merge(s3[["source_id", "M_RP"]], on="source_id", how="left")
    res = {"apogee_all_n": len(ap), "apogee_with_MRP": int(ap.M_RP.notna().sum())}
    ap["la"] = np.log10(ap.a_dom.astype(float))
    for band in BANDS:
        res[f"apogee_{band}"] = fit_band(ap, "FE_H", band)
        res[f"apogee_{band}_amp"] = fit_band(ap, "FE_H", band, extra=("la",))
    lo, hi = BANDS["main"]
    ap.loc[(ap.M_RP > lo) & (ap.M_RP < hi), ["source_id", "M_RP"]].to_csv(OUT / "apogee_mrp_main.csv", index=False)

    x = s3[(~s3.ell.astype(bool)) & (~s3.mc.astype(bool)) & (~s3.bulge.astype(bool)) & (s3.parallax_over_error > 5)].copy()
    x["y"] = x.lsp_dom.astype(float)
    x["la"] = np.log10(x.a_dom.astype(float))
    for band in BANDS:
        res[f"xgb_{band}"] = fit_band(x, "mh_xgboost", band)
        res[f"xgb_{band}_amp"] = fit_band(x, "mh_xgboost", band, extra=("la",))
    json.dump(res, open(OUT / "m01_galactic.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
