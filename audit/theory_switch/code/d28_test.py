"""PREREG28.md tests (cycle 24). Usage: python d28_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
ga = {"__file__": str(here.with_name("a25_test.py"))}
exec(compile(here.with_name("a25_test.py").read_text().split("def tests(D):\n    return {\"A1\"")[0], "a25", "exec"), ga)
st, G = ga["st"], ga["G"]; Z = 3.47
G = G.dropna(subset=["teff_gspspec_ann"]).copy(); G["TA"] = G.teff_gspspec_ann / 1000.0
D1 = st.ols(G[np.isfinite(G.A_LSP)], "lAl", ["M", "TA"], "M"); D1T = st.ols(G[np.isfinite(G.A_LSP)], "lAl", ["M", "TA"], "TA")
D2 = st.ols(G.dropna(subset=["lAp"]), "lAp", ["M", "TA"], "M"); D2T = st.ols(G.dropna(subset=["lAp"]), "lAp", ["M", "TA"], "TA")
a2 = {"coef": -0.454, "se": 0.036}
dz = (D1["coef"] - a2["coef"]) / np.hypot(D1["se"], a2["se"]); z1 = D1["coef"] / D1["se"]; z2 = D2["coef"] / D2["se"]
v = {"D1": "STEEPER WITH T CONTROL" if (dz <= -2 and z1 <= -Z) else "not steeper",
     "D2": "NEGATIVE" if z2 <= -Z else ("NOT SEEN" if abs(z2) < 1 else "inconclusive")}
res = {"D1": D1, "D1_T": D1T, "D1_diff_z": dz, "D2": D2, "D2_T": D2T, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_d28.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], r["coef"] / r["se"], r["n"])  # noqa
print("D1", f(D1), "T", f(D1T), "diff z %.1f" % dz); print("D2", f(D2), "T", f(D2T)); print(v)
