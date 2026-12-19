"""PREREG24.md tests (cycle 20): kinematic test on the ANN scale. Usage: python z24_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gc7 = {"__file__": str(here.with_name("c7_test.py"))}
exec(compile(here.with_name("c7_test.py").read_text().split("OUT = {\"G1_logratio\"")[0], "c7", "exec"), gc7)
gy = {"__file__": str(here.with_name("y23_test.py"))}
exec(compile(here.with_name("y23_test.py").read_text().split("OUT = {")[0], "y23", "exec"), gy)  # P with ANN, orich
go = gy["go"]; st, P = gy["st"], gy["P"]; Z = 3.44; DR3 = go["DR3"]; RNG = np.random.default_rng(24)
vmap, sinb, logd = gc7["g"]["vmap"], gc7["sinb"], gc7["logd"]
CT = ["TEFF", "EXT", "logd", "sinb"]
def parts(K):
    R = st.ols(K, "E4", ["V", *CT], "V"); F = st.ols(K, "ANN", ["V", *CT], "V"); O = st.ols(K.assign(MM=K.ANN), "E4", ["MM", "TEFF", "EXT"], "MM")
    return R, F, O
per, Ds, rs = {}, [], []
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd)
    K = O.dropna(subset=["V", "sinb", "logd"]).reset_index(drop=True)
    R, F, Oa = parts(K); Fx = st.ols(K, "M", ["V", *CT], "V"); Ox = st.ols(K, "E4", ["M", "TEFF", "EXT"], "M")
    d0 = R["coef"] / F["coef"] - Oa["coef"]; bs = []
    for _ in range(300):
        Kb = K.iloc[RNG.integers(0, len(K), len(K))].reset_index(drop=True)
        r, f, o = parts(Kb); bs.append(r["coef"] / f["coef"] - o["coef"])
    ex = st.ols(K, "E4", ["V", "ANN", "TEFF", "EXT", "logd", "sinb"], "V")
    per[k] = {"n": int(len(K)), "R": R, "F_ann": F, "O_ann": Oa, "F_xp": Fx, "O_xp": Ox, "IV_ann": R["coef"] / F["coef"], "IV_xp": R["coef"] / Fx["coef"],
              "D": {"coef": d0, "se": float(np.std(bs))}, "first_t": F["coef"] / F["se"], "EXPLORATORY_V_given_ANN": ex}
    rs.append(R)
CR = st.comb(rs); CR["per_survey_z"] = {k: per[k]["R"]["coef"] / per[k]["R"]["se"] for k in per}
use = [k for k in per if abs(per[k]["first_t"]) > 5]
CD = st.comb([per[k]["D"] for k in use]); CD["per_survey_z"] = {k: per[k]["D"]["coef"] / per[k]["D"]["se"] for k in per}; CD["used"] = use
npos = sum(1 for v in CR["per_survey_z"].values() if v >= 1.96)
v1 = "REAL" if (CR["sig"] >= Z and npos >= 2) else "not shown"
v2 = "KINEMATIC GRADIENT EXCEEDS ANN-[M/H] PREDICTION" if CD["sig"] <= -Z else ("CONSISTENT" if abs(CD["sig"]) < 2 else "inconclusive")
CF = st.comb([per[k]["F_ann"] for k in per]); CO = st.comb([per[k]["O_ann"] for k in per]); CFx = st.comb([per[k]["F_xp"] for k in per]); COx = st.comb([per[k]["O_xp"] for k in per])
CE = st.comb([per[k]["EXPLORATORY_V_given_ANN"] for k in per])
res = {"per_survey": per, "Z1": CR, "Z2": CD, "verdicts": {"Z1": v1, "Z2": v2},
       "desc": {"IV_ann_comb": CR["coef"] / CF["coef"], "O_ann_comb": CO["coef"], "IV_xp_comb": CR["coef"] / CFx["coef"], "O_xp_comb": COx["coef"], "EXPLORATORY_V_given_ANN": CE}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_z24.json").write_text(json.dumps(res, indent=1, default=float))
print("n", {k: per[k]["n"] for k in per}, "first-stage t", {k: round(per[k]["first_t"], 1) for k in per})
print("Z1 R %+.4f±%.4f z%+.2f per %s -> %s" % (CR["coef"], CR["se"], CR["sig"], {k: round(v, 1) for k, v in CR["per_survey_z"].items()}, v1))
print("Z2 D %+.3f±%.3f z%+.2f per %s -> %s" % (CD["coef"], CD["se"], CD["sig"], {k: round(v, 1) for k, v in CD["per_survey_z"].items()}, v2))
print("desc", {k: (round(v, 3) if isinstance(v, float) else (round(v["coef"], 4), round(v["se"], 4))) for k, v in res["desc"].items()})
print("per IV_ann", {k: round(per[k]["IV_ann"], 3) for k in per}, "O_ann", {k: round(per[k]["O_ann"]["coef"], 3) for k in per})
