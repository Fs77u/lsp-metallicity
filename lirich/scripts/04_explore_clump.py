"""Exploratory (not pre-registered): is the binary deficit of Li-rich stars in band B (clump region) an
evolutionary-state (RC vs RGB) effect or a period effect? Output: results/explore_clump.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *
ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data"
g = pd.read_parquet(D / "galah.parquet"); m = pd.read_parquet(D / "gaia.parquet"); n = pd.read_parquet(D / "nss.parquet")
for c in m.columns:
    if c != "rv_assumed_sb2": m[c] = pd.to_numeric(m[c], errors="coerce")
g["gaiadr3_source_id"] = g.gaiadr3_source_id.astype("Int64")
df = g.merge(m, left_on="gaiadr3_source_id", right_on="dr3_id")
n["sid"] = pd.to_numeric(n.source_id).astype(np.int64); n["period"] = pd.to_numeric(n.get("period"), errors="coerce")
nss = n[n.table.isin(["two_body", "non_linear", "multiple", "accel"])]
df["in_nss"] = df.source_id.astype(np.int64).isin(set(nss.sid))
P = n[n.table == "two_body"].groupby("sid").period.min()
df["P"] = df.source_id.astype(np.int64).map(P)
df = base_sample(df); df["band"] = band(df); grp = li_group(df)
out = {}
# RGB ridge from pure-RGB band A + lower part: Teff = a + b*logg + c*feh fitted on band-A controls, extrapolated
A = df[(df.band == "A") & (grp == "ctrl")]
X = np.column_stack([np.ones(len(A)), A.logg, A.fe_h]); coef = np.linalg.lstsq(X, A.teff, rcond=None)[0]
df["dT"] = df.teff - np.column_stack([np.ones(len(df)), df.logg, df.fe_h]) @ coef
B = df[df.band == "B"]; gb = grp[B.index]
out["dT_median"] = {"rich": float(B.dT[gb == "rich"].median()), "ctrl": float(B.dT[gb == "ctrl"].median())}
# control binary fraction vs dT (RC-like = hotter than RGB ridge)
bins = [-1e9, -100, 0, 100, 200, 300, 1e9]
c = B[gb == "ctrl"]; out["ctrl_f_vs_dT"] = c.groupby(pd.cut(c.dT, bins), observed=True).apply(lambda x: [len(x), float(binflag(x).mean())]).astype(str).rename(index=str).to_dict()
r = B[gb == "rich"]; out["rich_f_vs_dT"] = r.groupby(pd.cut(r.dT, bins), observed=True).apply(lambda x: [len(x), float(binflag(x).mean())]).astype(str).rename(index=str).to_dict()
# matched test adding dT as a matching variable (RC-likeness)
SCALE["dT"] = 50.0
def mt(d, ind):
    gg = li_group(d); R_, C_ = d[gg == "rich"], d[gg == "ctrl"]
    rk, cj, dr = match(R_, C_, extra=("dT",))
    return ratio(ind(rk).to_numpy(), ind(C_).to_numpy()[cj])
out["B_match_dT"] = mt(B, binflag)
out["B_match_dT_longP_gt1000"] = mt(B, lambda x: (x.P > 1000).astype(float))
out["B_match_dT_shortP_lt1000"] = mt(B, lambda x: (x.P <= 1000).astype(float))
out["B_RClike_dT_gt150"] = mt(B[B.dT > 150], binflag)
out["A_match_dT"] = mt(df[df.band == "A"], binflag)
print(json.dumps(out, indent=1, default=str))
json.dump(out, open(ROOT / "results" / "explore_clump.json", "w"), indent=1, default=str)
