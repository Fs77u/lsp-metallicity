"""Missing giants, step 2b: rerun R0/T1/T2 with the top bin ([M/H] >= 0.4) taken from the all-sky fetch (01c)
and every other bin from the quarter-sky sample (01_fetch), as written in the preregistration addendum.
Also checks how complete the W1 < 12.5 pre-cut is for d < 2 kpc, on the sky area the two samples share.
Outputs go to results/allsky_highbin/ (same file names as 02_tests.py).
"""
from pathlib import Path
import importlib
import json
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t = importlib.import_module("02_tests")
ROOT = HERE.parents[1]
D0 = ROOT / "missing_giants" / "data"
D1 = D0 / "allsky_highbin"
OUT = ROOT / "missing_giants" / "results" / "allsky_highbin"


def main():
    D1.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    q = pd.read_parquet(D0 / "giants_dr3.parquet")
    mr = pd.read_parquet(D0 / "metalrich_allsky.parquet")
    # completeness of the W1 pre-cut: quarter-sky stars with mh >= 0.4 inside d < 2 kpc that the all-sky fetch should hold
    qq = q[(q.mh_xgboost >= 0.4) & (q.parallax > 0.5) & (q.ruwe < 1.1)]
    comp = qq.source_id.isin(mr.source_id).mean()
    qq1 = qq[qq.parallax > 1.0]
    comp1 = qq1.source_id.isin(mr.source_id).mean()
    comb = pd.concat([q[q.mh_xgboost < 0.4], mr[q.columns.intersection(mr.columns)]], ignore_index=True)
    comb = comb.drop_duplicates("source_id")
    comb.to_parquet(D1 / "giants_dr3.parquet")
    t.D, t.OUT = D1, OUT
    t.main()
    s = json.load(open(OUT / "summary.json"))
    s["w1_completeness_2kpc"] = comp
    s["w1_completeness_1kpc"] = comp1
    s["n_quarter_high_2kpc"] = int(len(qq))
    s["note"] = "top bin all-sky (W1<12.5 pre-cut), other bins quarter-sky; 4 kpc rows are incomplete in the top bin"
    json.dump(s, open(OUT / "summary.json", "w"), ensure_ascii=False, indent=1, default=float)
    print("W1 completeness d<2kpc", comp, "d<1kpc", comp1, "of", len(qq), len(qq1))


if __name__ == "__main__":
    main()
