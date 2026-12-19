"""PREREG30.md tests (cycle 26): APOGEE bright/faint split. Usage: python f30_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gy = {"__file__": str(here.with_name("y23_test.py"))}
exec(compile(here.with_name("y23_test.py").read_text().split("OUT = {")[0], "y23", "exec"), gy)
st, P, A = gy["st"], gy["P"], gy["A"]; Z = 3.48
tmap = dict(zip(A.source_id.astype(np.int64), A.teff_gspspec_ann))
D = P["APOGEE"].dropna(subset=["ANN", "phot_g_mean_mag"]).copy(); D["TA"] = D.source_id.astype(np.int64).map(tmap) / 1000.0; D = D.dropna(subset=["TA"])
D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); Q = D.dropna(subset=["lAp"]).copy(); med = float(Q.phot_g_mean_mag.median())
def mk(X):
    X = X.copy(); X["bright"] = (X.phot_g_mean_mag < med).astype(float); X["ANNxbright"] = X.ANN * X.bright; return X
Q = mk(Q); L = mk(D[np.isfinite(D.A_LSP)])
z = lambda r: r["coef"] / r["se"]  # noqa
faint = st.ols(Q[Q.bright == 0], "lAp", ["ANN", "TA"], "ANN"); bright = st.ols(Q[Q.bright == 1], "lAp", ["ANN", "TA"], "ANN")
G2 = st.ols(Q, "lAp", ["ANN", "TA", "bright", "ANNxbright"], "ANNxbright")
if z(faint) < 1.96 and z(G2) >= 1.96:
    v1 = "FLIP CONFINED TO BRIGHT"
elif z(faint) >= 1.96 and z(bright) >= 1.96:
    v1 = "FLIP IN BOTH"
else:
    v1 = "unclear"
desc = {"median_G": med, "LSP_faint": st.ols(L[L.bright == 0], "lAl", ["ANN", "TA"], "ANN"), "LSP_bright": st.ols(L[L.bright == 1], "lAl", ["ANN", "TA"], "ANN")}
res = {"G1_faint": faint, "bright": bright, "G2": G2, "verdicts": {"G1": v1, "G2": "SUBSETS DIFFER" if abs(z(G2)) >= Z else "not shown"}, "desc": desc}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_f30.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("median G %.2f" % med, "faint", f(faint), "bright", f(bright), "G2", f(G2)); print("LSP faint", f(desc["LSP_faint"]), "bright", f(desc["LSP_bright"])); print(res["verdicts"])
