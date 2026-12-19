"""PREREG43.md test (cycle 39). Usage: python s43_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
st, G = gn["st"], gn["G"].copy(); Z = 3.53
G["lPL"] = np.log10(G.P_LSP); G["lPp"] = np.log10(G.P_puls)
H = G[np.isfinite(G.A_LSP) & np.isfinite(G.lPL)]
z = lambda r: r["coef"] / r["se"]  # noqa
Y = st.ols(H, "lAl", ["V", "TA", "logd", "sinb", "lPL"], "V"); YP = st.ols(H, "lAl", ["V", "TA", "logd", "sinb", "lPL"], "lPL")
H2 = H[np.isfinite(H.lPp)]; Yp = st.ols(H2, "lAl", ["V", "TA", "logd", "sinb", "lPp"], "V")
v = "SURVIVES AT FIXED LSP PERIOD" if z(Y) >= Z else ("REMOVED BY LSP PERIOD" if abs(z(Y)) < 1 else "partly")
res = {"Y43": Y, "lPLSP_coef": YP, "desc_with_Ppuls": Yp, "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_s43.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("Y43", f(Y), "| logP_LSP coef", f(YP), "| with logP_puls instead", f(Yp), v)
