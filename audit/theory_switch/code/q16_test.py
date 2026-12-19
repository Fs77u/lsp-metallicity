"""PREREG16.md tests (cycle 12). Deviation (data availability, recorded in RESULTS.md): the Gaia-archive AllWISE table has no
w3sat/w4sat/nb columns; Q1 uses w4mpro >= -0.4 (saturation limit), ext_flag == 0, and the existing cc_flags '0' cut.
Usage: python q16_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P, inp = go["st"], go["P"], Path(argv[2]); Z = 3.36; DR3 = go["DR3"]
AW = pd.read_parquet(inp / "allwise_dr3.parquet").drop_duplicates("sid"); w4m = dict(zip(AW.sid.astype(np.int64), AW.w4mpro))
AQ = pd.read_parquet(inp / "allwise_quality.parquet").drop_duplicates("sid"); ext = dict(zip(AQ.sid.astype(np.int64), AQ.ext_flag))
out = {}
for k, D in P.items():
    if k == "GALAH":
        orich = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        orich = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        orich = pd.Series(True, index=D.index)
    O = D[orich].dropna(subset=["E4"]).copy(); O = O[O[go["KC"][k]].abs() < 50]; i = O[DR3[k]].astype(np.int64)
    O["w4"] = i.map(w4m); O["extf"] = i.map(ext)
    O["Pdom"] = np.where(O.A_LSP.fillna(0) >= O.Ap.fillna(0), O.P_LSP, O.P_puls); O["lPd"] = np.log10(O.Pdom)
    clean = (O.w4 >= -0.4) & (O.extf == 0)
    Cl = O[clean]
    out[k] = {"n_orich": int(len(O)), "n_removed_saturated": int((O.w4 < -0.4).sum()), "n_removed_extended": int((O.extf != 0).sum()),
              "Q1": st.ols(Cl, "E4", ["M", "TEFF", "EXT"], "M"),
              "Q2": st.ols(O.dropna(subset=["lPd"]), "E4", ["M", "TEFF", "EXT", "lPd"], "M"),
              "Q2_lPd": st.ols(O.dropna(subset=["lPd"]), "E4", ["M", "TEFF", "EXT", "lPd"], "lPd"),
              "Q3": st.ols(Cl.dropna(subset=["lPd", "lA"]), "E4", ["M", "TEFF", "EXT", "lPd", "lA"], "M")}
C = {}
for key in ("Q1", "Q2", "Q2_lPd", "Q3"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
vd = lambda z: "SURVIVES" if z <= -Z else ("fails" if abs(z) < 1 else "inconclusive")  # noqa
v = {q: vd(C[q]["sig"]) for q in ("Q1", "Q2", "Q3")}
r14 = json.loads((Path(argv[3]) / "results_r14.json").read_text())
ivo = r14["IV_over_O"]; se_ivo = abs(ivo) * np.hypot(r14["IV_se"] / abs(r14["IV"]), r14["combined"]["R1_O"]["se"] / abs(r14["combined"]["R1_O"]["coef"]))
res = {"per_survey": out, "combined": C, "verdicts": v, "IV_over_O": ivo, "IV_over_O_95": [ivo - 1.96 * se_ivo, ivo + 1.96 * se_ivo]}
(Path(argv[3]) / "results_q16.json").write_text(json.dumps(res, indent=1, default=float))
print({k: (out[k]["n_orich"], out[k]["n_removed_saturated"], out[k]["n_removed_extended"], out[k]["Q1"]["n"]) for k in out})
for h, c in C.items():
    print("%-7s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print(v, "IV/O %.2f, 95%% [%.2f, %.2f]" % (ivo, *res["IV_over_O_95"]))
