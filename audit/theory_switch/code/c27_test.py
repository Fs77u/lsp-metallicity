"""PREREG27.md tests (cycle 23): ANN temperature control. Usage: python c27_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gy = {"__file__": str(here.with_name("y23_test.py"))}
exec(compile(here.with_name("y23_test.py").read_text().split("OUT = {")[0], "y23", "exec"), gy)
st, P, A, DR4 = gy["st"], gy["P"], gy["A"], gy["DR4"]
tmap = dict(zip(A.source_id.astype(np.int64), A.teff_gspspec_ann))
out = {}
for k, D in P.items():
    D = D.dropna(subset=["ANN"]).copy(); D["TA"] = D[DR4[k]].astype(np.int64).map(tmap) / 1000.0; D["lAp"] = np.log10(D.Ap.where(D.Ap > 0))
    L = D[np.isfinite(D.A_LSP)].dropna(subset=["TA"]); Q = D.dropna(subset=["lAp", "TA"])
    out[k] = {"lALSP": st.ols(L, "lAl", ["ANN", "TA"], "ANN"), "lALSP_T": st.ols(L, "lAl", ["ANN", "TA"], "TA"),
              "lApuls": st.ols(Q, "lAp", ["ANN", "TA"], "ANN"), "lApuls_T": st.ols(Q, "lAp", ["ANN", "TA"], "TA")}
z = lambda r: r["coef"] / r["se"]  # noqa
vd = lambda r: "FLIP REMOVED" if z(r) <= -1.96 else ("FLIP PERSISTS" if z(r) >= 1.96 else "unclear")  # noqa
res = {"per_survey": out, "verdicts": {"C1": vd(out["APOGEE"]["lALSP"]), "C2": vd(out["APOGEE"]["lApuls"])}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_c27.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
for k, o in out.items():
    print(k, "LSP", f(o["lALSP"]), "T/1000K", f(o["lALSP_T"]), "| puls", f(o["lApuls"]), "T", f(o["lApuls_T"]))
print(res["verdicts"])
