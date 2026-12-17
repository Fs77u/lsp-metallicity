"""Exploratory (after the pre-registered tests): does the top-bin deficit show up with APOGEE DR17 [M/H]?
Uses the combined sample (quarter sky + all-sky top XP bin) x allStarLite; stages from 02 (XP-bin clump line).
Usage: python 05_explore_apogee.py <allStarLite.fits>  -> results/explore_apogee.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "missing_giants" / "results"
g = pd.read_parquet(ROOT / "missing_giants" / "data" / "allsky_highbin" / "giants_sel.parquet")
with fits.open(sys.argv[1], memmap=True) as h:
    d = h[1].data
    a = pd.DataFrame(dict(source_id=d["GAIAEDR3_SOURCE_ID"].astype(np.int64), M_H=d["M_H"].astype(float),
                          snr=d["SNR"].astype(float), flag=d["ASPCAPFLAG"].astype(np.int64)))
a = a[(a.source_id > 0) & np.isfinite(a.M_H) & (a.snr > 70) & ((a.flag & (1 << 23)) == 0)]
a = a.sort_values("snr", ascending=False).drop_duplicates("source_id")
x = g[g.stage != "out"].merge(a, on="source_id")
rows = []
for dmax in (2000, 4000):
    y = x[x.dist < dmax]
    for col in ("M_H", "mh_xgboost"):
        for lo, hi in ((0.0, 0.1), (0.2, 0.3), (0.3, 0.4), (0.4, 9)):
            z = y[(y[col] >= lo) & (y[col] < hi)]
            rows.append(dict(dmax=dmax, scale=col, bin=lo, n=len(z), n_U=int((z.stage == "U").sum()),
                             f_U=(z.stage == "U").mean() if len(z) else np.nan))
t = pd.DataFrame(rows)
t["D"] = t.groupby(["dmax", "scale"]).f_U.transform(lambda s: s / s.iloc[0])
t.to_csv(R / "explore_apogee.csv", index=False)
print(t.round(3).to_string())
