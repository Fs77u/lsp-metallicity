"""Post hoc (not pre-registered) description of the APOGEE ASPCAP T_eff<=3500 K group with independent indicators.
Usage: python x1_cool_posthoc.py APOGEE_FROM_PROJECT.parquet XGB.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "referee5")); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
s = pd.read_parquet(sys.argv[1]); s = s[s.score_lpv >= 3]; X = pd.read_parquet(sys.argv[2])
A = base_cuts(s).rename(columns={"FE_H": "FE"}); A["TX"] = A.edr3_id.astype(np.int64).map(dict(zip(X.sid.astype(np.int64), X.teff_xgboost)))
A["JKraw"] = A.J - A.K; A["JK0"] = A.JKraw - 1.5 * A.AK_TARG.clip(lower=0)
c = A.TEFF <= 3500; o = {}
for lab, m in [("ASPCAP<=3500", c), ("ASPCAP>3500", ~c)]:
    D = A[m]; o[lab] = {"n": int(m.sum()), "median XGB Teff": float(D.TX.median()), "frac XGB>3500": float((D.TX > 3500).mean()),
                        "median JK raw": float(D.JKraw.median()), "median JK0": float(D.JK0.median()), "median AK_TARG": float(D.AK_TARG.median()),
                        "median [Fe/H]": float(D.FE.median()), "median MKs": float(D.MKs.median()), "LSP frac": float(D.y.mean()),
                        "median ASPCAP-XGB": float((D.TEFF - D.TX).median())}
# within ASPCAP<=3500: does ASPCAP-XGB Teff difference correlate with [Fe/H]?
D = A[c].dropna(subset=["TX"]); o["ASPCAP<=3500: slope of (ASPCAP-XGB) on [Fe/H] [K/dex]"] = float(np.polyfit(D.FE, D.TEFF - D.TX, 1)[0])
o["ASPCAP<=3500: corr(FE, ASPCAP-XGB)"] = float(np.corrcoef(D.FE, D.TEFF - D.TX)[0, 1])
o["ASPCAP<=3500 & XGB<=3500: beta"] = beta(A[c & (A.TX <= 3500)]); o["ASPCAP<=3500 & XGB>3500: beta"] = beta(A[c & (A.TX > 3500)])
o["ASPCAP>3500 & XGB<=3500: beta"] = beta(A[~c & (A.TX <= 3500)])
o["raw J-K cut (no dereddening) at ASPCAP median 3500: n redder"] = None
json.dump(o, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(o, indent=1, default=float))
