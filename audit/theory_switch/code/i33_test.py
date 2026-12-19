"""PREREG33.md tests (cycle 29): age and the kinematic dust gradient (APOGEE). Usage: python i33_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__); inp = Path(argv[2])
gz = {"__file__": str(here.with_name("z24_test.py"))}
exec(compile(here.with_name("z24_test.py").read_text().split("per, Ds, rs = {}, [], []")[0], "z24", "exec"), gz)
st, P, DR3, vmap, sinb, logd = gz["st"], gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]; Z = 3.50
S = pd.read_parquet(inp / "stage4_apogee_stars.parquet")[["source_id", "nn_age_lowess_correct"]].dropna().drop_duplicates("source_id")
amap = dict(zip(S.source_id.astype(np.int64), S.nn_age_lowess_correct))
D = P["APOGEE"]; O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3["APOGEE"]].astype(np.int64)
O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd); O["AGE"] = O.source_id.astype(np.int64).map(amap)
K = O.dropna(subset=["V", "sinb", "logd", "AGE"])
CT = ["TEFF", "EXT", "logd", "sinb"]
J1 = st.ols(K, "E4", ["AGE", *CT], "AGE"); Vno = st.ols(K, "E4", ["V", *CT], "V"); Vage = st.ols(K, "E4", ["V", "AGE", *CT], "V")
AV = st.ols(K, "AGE", ["V", *CT], "V")
z = lambda r: r["coef"] / r["se"]  # noqa
v1 = "OLDER STARS DUSTIER" if z(J1) >= Z else ("YOUNGER STARS DUSTIER" if z(J1) <= -Z else "not shown")
v2 = "AGE EXPLAINS IT" if (abs(z(Vage)) < 1 and Vage["coef"] < 0.5 * Vno["coef"]) else ("NOT EXPLAINED BY AGE" if z(Vage) >= 3.0 else "partly")
res = {"n": int(len(K)), "J1": J1, "V_without_age": Vno, "V_with_age": Vage, "age_on_V": AV, "verdicts": {"J1": v1, "J2": v2}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_i33.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("n", len(K), "J1 age", f(J1), "| V no age", f(Vno), "V with age", f(Vage), "| age on V", f(AV)); print(res["verdicts"])
