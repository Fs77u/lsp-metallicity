"""PREREG13.md tests (cycle 9). Usage: python c13_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gv = {"__file__": str(here.with_name("v9_test.py"))}; exec(compile(here.with_name("v9_test.py").read_text().split("OUT = {")[0], "v9", "exec"), gv)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P, vmap = go["st"], go["P"], gv["vmap"]; Z = 3.32
DR3 = go["DR3"]; out = {}
for k, D in P.items():
    if k == "GALAH":
        orich = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        orich = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        orich = pd.Series(True, index=D.index)
    O = D[orich].dropna(subset=["E4"]).copy(); O = O[O[go["KC"][k]].abs() < 50]  # data fix: DR19 sentinel K
    O["V"] = O[DR3[k]].astype(np.int64).map(vmap); O.loc[O.V >= 5, "V"] = np.nan  # PREREG9 rule V_pec < 500 km/s
    O["W34"] = O.E4 - O.E3
    out[k] = {"n_orich_E4": int(len(O)), "n_removed_carbon_or_unknown": int((~orich).sum()),
              "C1": st.ols(O, "E4", ["M", "TEFF", "EXT"], "M"),
              "C2": st.ols(O.dropna(subset=["lA"]), "E4", ["M", "TEFF", "EXT", "lA"], "M"),
              "C2_lA": st.ols(O.dropna(subset=["lA"]), "E4", ["M", "TEFF", "EXT", "lA"], "lA"),
              "C3": st.ols(O.dropna(subset=["V"]), "E4", ["M", "TEFF", "EXT", "V"], "M"),
              "W3W4_desc": st.ols(O.dropna(subset=["W34"]), "W34", ["M", "TEFF", "EXT"], "M")}
C = {}
for key in ("C1", "C2", "C2_lA", "C3", "W3W4_desc"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
v = {"C1": "O-RICH STARS SHOW IT" if C["C1"]["sig"] <= -Z else ("carbon stars explain it" if abs(C["C1"]["sig"]) < 1 else "inconclusive"),
     "C2": "MORE DUST PER UNIT VARIABILITY AT LOW [M/H]" if C["C2"]["sig"] <= -Z else "not shown",
     "C3": "METALLICITY AT FIXED KINEMATICS" if C["C3"]["sig"] <= -Z else "not shown"}
res = {"per_survey": out, "combined": C, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_c13.json").write_text(json.dumps(res, indent=1, default=float))
print({k: (out[k]["n_orich_E4"], out[k]["n_removed_carbon_or_unknown"]) for k in out})
for h, c in C.items():
    print("%-10s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print(v)
