"""PREREG26.md tests (cycle 22): APOGEE sign flip on ANN. Usage: python b26_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gy = {"__file__": str(here.with_name("y23_test.py"))}
exec(compile(here.with_name("y23_test.py").read_text().split("OUT = {")[0], "y23", "exec"), gy)
st, P = gy["st"], gy["P"]; Z = 3.46
def prep(D):
    D = D.dropna(subset=["ANN"]).copy(); D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); return D
A = prep(P["APOGEE"]); A["S"] = (A.b.abs() > 5) & (A.parallax_over_error > 5); A["notS"] = (~A.S).astype(float); A["ANNxnotS"] = A.ANN * A.notS
L = A[np.isfinite(A.A_LSP)]; S = A[A.S]
def zr(r):
    return r["coef"] / r["se"]
def verdict(r):
    z = zr(r)
    return "FLIP REMOVED" if z <= -1.96 else ("FLIP PERSISTS" if z >= 1.96 else "unclear")
B1 = st.ols(S[np.isfinite(S.A_LSP)].assign(MM=lambda d: d.ANN), "lAl", ["MM"], "MM")
B2 = st.ols(S.dropna(subset=["lAp"]).assign(MM=lambda d: d.ANN), "lAp", ["MM"], "MM")
B3 = st.ols(L, "lAl", ["ANN", "notS", "ANNxnotS"], "ANNxnotS")
desc = {"n_S": int(A.S.sum()), "n_notS": int((~A.S).sum()),
        "notS_lALSP": st.ols(A[~A.S & np.isfinite(A.A_LSP)].assign(MM=lambda d: d.ANN), "lAl", ["MM"], "MM"),
        "notS_lApuls": st.ols(A[~A.S].dropna(subset=["lAp"]).assign(MM=lambda d: d.ANN), "lAp", ["MM"], "MM")}
for k, pc in (("GALAH", ("parallax", "parallax_error")), ("DR19", ("plx", "e_plx"))):
    D = prep(P[k]); D = D[(D[pc[0]] / D[pc[1]]) > 5]
    desc[k] = {"n": int(len(D)), "lALSP": st.ols(D[np.isfinite(D.A_LSP)].assign(MM=lambda d: d.ANN), "lAl", ["MM"], "MM"),
               "lApuls": st.ols(D.dropna(subset=["lAp"]).assign(MM=lambda d: d.ANN), "lAp", ["MM"], "MM")}
res = {"B1": B1, "B2": B2, "B3": B3, "verdicts": {"B1": verdict(B1), "B2": verdict(B2), "B3": "SUBSET DIFFERS" if abs(zr(B3)) >= Z else "not shown"}, "desc": desc}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_b26.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], zr(r), r["n"])  # noqa
print("n_S", desc["n_S"], "n_notS", desc["n_notS"]); print("B1", f(B1), "B2", f(B2), "B3", f(B3)); print(res["verdicts"])
print("notS", f(desc["notS_lALSP"]), f(desc["notS_lApuls"]))
for k in ("GALAH", "DR19"):
    print(k, desc[k]["n"], f(desc[k]["lALSP"]), f(desc[k]["lApuls"]))
