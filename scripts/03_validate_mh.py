"""Step 3: how far can the LPV metallicities be trusted?

Compares calibrated GSP-Spec [M/H] (several quality cuts) and GSP-Phot [M/H]
with the APOGEE-trained XGBoost [M/H] (step 1b) for the step-1 sample.
Writes results/mh_validation.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main():
    d = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    x = pd.read_parquet(ROOT / "data" / "xgboost_mh.parquet")
    m = d.merge(x, on="source_id")
    f = m["flags_gspspec"].fillna("9" * 13).astype(str)
    strict = f.str[:13] == "0" * 13
    medium = f.str[6].isin(list("01")) & f.str[7].isin(list("01"))
    rows = []
    for col, name, sel in [
        ("mh_gspspec", "gspspec_all", np.ones(len(m), bool)),
        ("mh_gspspec", "gspspec_medium(flags7,8<=1)", medium),
        ("mh_gspspec", "gspspec_strict(flags1-13=0)", strict),
        ("mh_gspphot", "gspphot_all", np.ones(len(m), bool)),
    ]:
        mm = m[sel & m[col].notna() & m["mh_xgboost"].notna()]
        diff = mm[col] - mm["mh_xgboost"]
        rows.append(dict(source=name, n=len(mm),
                         pearson_r=mm[[col, "mh_xgboost"]].corr().iloc[0, 1],
                         median_offset=diff.median(),
                         robust_scatter=1.4826 * np.median(np.abs(diff - diff.median()))))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "mh_validation.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
