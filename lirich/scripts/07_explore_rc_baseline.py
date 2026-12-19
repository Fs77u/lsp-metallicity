"""Exploratory (not pre-registered): band-B Li-rich stars vs *seismic* RC / RGB controls (pure state labels),
to see how much of R=0.29 the RC-vs-RGB mix explains. Output: results/explore_rc_baseline.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *
ROOT = Path(__file__).resolve().parents[1]; D = ROOT / "data"
g = pd.read_parquet(D / "galah.parquet"); m = pd.read_parquet(D / "gaia.parquet"); n = pd.read_parquet(D / "nss.parquet"); s = pd.read_parquet(D / "seismic.parquet")
for c in m.columns:
    if c != "rv_assumed_sb2": m[c] = pd.to_numeric(m[c], errors="coerce")
g["gaiadr3_source_id"] = g.gaiadr3_source_id.astype("Int64")
df = g.merge(m, left_on="gaiadr3_source_id", right_on="dr3_id")
df["in_nss"] = df.source_id.astype(np.int64).isin(set(pd.to_numeric(n.source_id[n.table.isin(["two_body", "non_linear", "multiple", "accel"])]).astype(np.int64)))
s = s.dropna(subset=["dr3_id"]); s["sid3"] = s.dr3_id.astype("int64")
df = df.merge(s[["sid3", "EV"]].drop_duplicates("sid3"), left_on="gaiadr3_source_id", right_on="sid3", how="left")
df = base_sample(df); df["band"] = band(df); grp = li_group(df)
out = {}
B = df[df.band == "B"]; gb = grp[B.index]
rich = B[gb == "rich"]
for st in ("RC", "RGB"):
    ctrl = df[(df.EV == st) & (grp == "ctrl") & (df.band == "B")]
    rk, cj, dr = match(rich, ctrl)
    out[f"bandB_rich_vs_seismic_{st}_ctrl"] = dict(ratio(binflag(rk).to_numpy(), binflag(ctrl).to_numpy()[cj]), n_ctrl_pool=len(ctrl), dropped=dr)
out["binary_rate_bandB"] = {k: dict(n=int(len(x)), f=float(binflag(x).mean())) for k, x in
                            {"seismic_RC_ctrl": B[(B.EV == "RC") & (gb == "ctrl")], "seismic_RGB_ctrl": B[(B.EV == "RGB") & (gb == "ctrl")],
                             "all_ctrl": B[gb == "ctrl"], "all_rich": rich, "seismic_RC_rich": B[(B.EV == "RC") & (gb == "rich")]}.items()}
print(json.dumps(out, indent=1, default=float))
json.dump(out, open(ROOT / "results" / "explore_rc_baseline.json", "w"), indent=1, default=float)
