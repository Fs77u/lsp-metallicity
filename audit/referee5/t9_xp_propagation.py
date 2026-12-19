"""T9 (pre-registered, PREREGISTRATION.md addendum 2, commit 2c163c3): propagation of XP scale distortions into the XP slope.
Proxy on the APOGEE sample; APOGEE [Fe/H] taken as truth. Usage: python t9_xp_propagation.py APOGEE_FROM_PROJECT.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

src, outp = sys.argv[1:3]
s = pd.read_parquet(src); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
B = A[A.mh_xgboost.notna()].copy()
Z = B.FE.to_numpy(float); XP = B.mh_xgboost.to_numpy(float)
out = {"n APOGEE": int(len(A)), "n with XP": int(len(B))}
# (a) empirical
sl, ic = np.polyfit(Z, XP, 1)
out["(a) OLS XP = a + s*Z"] = {"s": float(sl), "a": float(ic), "rms resid": float(np.std(XP - (ic + sl * Z)))}
bz = beta(B); bx = beta(B.assign(FE=B.mh_xgboost))
out["(a) beta APOGEE / XP same stars"] = [bz, bx, float(bx["beta"] / bz["beta"])]
# (b) simulation
rng = np.random.default_rng(20261219)
la = np.log10(B.a_dom.to_numpy(float)); la_c = la - np.median(la)
out["median log10 A_dom LSP / non-LSP"] = [float(np.median(la[B.y == 1])), float(np.median(la[B.y == 0]))]
sims = {}
for sc in (1.0, 0.77, 0.57):
    for g in (0.0, -0.23, -0.29):
        r = []
        for k in range(200):
            xs = Z.mean() + sc * (Z - Z.mean()) + g * la_c + rng.normal(0, 0.11, len(Z))
            r.append(beta(B.assign(FE=xs))["beta"])
        r = np.array(r); F = r.mean() / bz["beta"]
        sims[f"s={sc},gamma={g}"] = {"beta_sim mean": float(r.mean()), "beta_sim sd": float(r.std()), "F": float(F),
                                       "wide beta corrected (-0.441/F)": float(-0.441 / F)}
out["(b,c) simulation"] = sims
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
