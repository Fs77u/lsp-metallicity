"""PREREG14.md tests (cycle 10). Usage: python r14_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gc7 = {"__file__": str(here.with_name("c7_test.py"))}
exec(compile(here.with_name("c7_test.py").read_text().split("OUT = {\"G1_logratio\"")[0], "c7", "exec"), gc7)  # vmap, sinb, logd maps
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P = go["st"], go["P"]; Z = 3.34; DR3 = go["DR3"]
vmap, sinb, logd = gc7["g"]["vmap"], gc7["sinb"], gc7["logd"]
out = {}
for k, D in P.items():
    if k == "GALAH":
        orich = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        orich = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        orich = pd.Series(True, index=D.index)
    O = D[orich].dropna(subset=["E4"]).copy(); O = O[O[go["KC"][k]].abs() < 50]; i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd); O["dXP"] = O.XP - O.FE
    K = O.dropna(subset=["V", "sinb", "logd"])
    out[k] = {"R1_R": st.ols(K, "E4", ["V", "TEFF", "EXT", "logd", "sinb"], "V"), "R1_F": st.ols(K, "M", ["V", "TEFF", "EXT", "logd", "sinb"], "V"),
              "R1_O": st.ols(K, "E4", ["M", "TEFF", "EXT"], "M"),
              "R2": st.ols(O.dropna(subset=["dXP"]), "dXP", ["E4", "TEFF", "EXT"], "E4"),
              "R3": st.ols(O.assign(FEs=O.FE), "E4", ["FEs", "TEFF", "EXT"], "FEs")}
C = {}
for key in ("R1_R", "R1_F", "R1_O", "R2", "R3"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
iv = C["R1_R"]["coef"] / C["R1_F"]["coef"]
iv_se = abs(iv) * np.hypot(C["R1_R"]["se"] / C["R1_R"]["coef"], C["R1_F"]["se"] / C["R1_F"]["coef"])
v = {"R1": "REAL POPULATION GRADIENT" if C["R1_R"]["sig"] >= Z else "not shown",
     "R2": "XP READOUT BIASED BY DUST" if C["R2"]["sig"] <= -Z else "no readout bias detected",
     "R3": "SEEN WITH SPECTROSCOPIC [Fe/H]" if C["R3"]["sig"] <= -Z else "not shown"}
res = {"per_survey": out, "combined": C, "IV": iv, "IV_se": iv_se, "IV_over_O": iv / C["R1_O"]["coef"], "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_r14.json").write_text(json.dumps(res, indent=1, default=float))
for h, c in C.items():
    print("%-6s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print("IV %.3f ± %.3f  IV/O %.2f" % (iv, iv_se, iv / C["R1_O"]["coef"]), v)
