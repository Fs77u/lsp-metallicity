"""PREREG15.md tests (cycle 11, silicate index). Usage: python s15_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P = go["st"], go["P"]; Z = 3.35
Q = {}
for k, D in P.items():
    if k == "GALAH":
        orich = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        orich = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        orich = pd.Series(True, index=D.index)
    O = D[orich].dropna(subset=["E3", "E4"]).copy(); O = O[O[go["KC"][k]].abs() < 50]
    O["Si"] = O.E3 - 0.737 * O.E4; Q[k] = O
med = float(pd.concat([Q[k].E4 for k in Q]).median()); out = {}
for k, O in Q.items():
    out[k] = {"n": int(len(O)), "n_dusty": int((O.E4 > med).sum()),
              "S1": st.ols(O, "Si", ["M", "TEFF", "EXT", "E4"], "M"), "S2": st.ols(O[O.E4 > med], "Si", ["M", "TEFF", "EXT", "E4"], "M"),
              "S1_E4coef": st.ols(O, "Si", ["M", "TEFF", "EXT", "E4"], "E4")}
C = {}
for key in ("S1", "S2", "S1_E4coef"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
vd = lambda z: "LESS SILICATE AT LOW [M/H]" if z >= Z else ("MORE SILICATE AT LOW [M/H]" if z <= -Z else "not detected")  # noqa
v = {"S1": vd(C["S1"]["sig"]), "S2": vd(C["S2"]["sig"])}
res = {"median_E4": med, "per_survey": out, "combined": C, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_s15.json").write_text(json.dumps(res, indent=1, default=float))
print({k: (out[k]["n"], out[k]["n_dusty"]) for k in out}, "median K-W4", round(med, 3))
for h, c in C.items():
    print("%-10s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print(v)
