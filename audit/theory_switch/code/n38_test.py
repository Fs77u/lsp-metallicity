"""PREREG38.md tests (cycle 34). Usage: python n38_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gj = {"__file__": str(here.with_name("j34_test.py"))}
exec(compile(here.with_name("j34_test.py").read_text().split("\nK1 = st.ols")[0], "j34", "exec"), gj)
st = gj["st"]; Z = 3.52
# j34's G was filtered on E4; rebuild without the dust requirement
gg = gj["gg"]; G = gg["samples"]["GaiaOnly"].copy(); K = gj["K"]
G = G.merge(K[["source_id", "V", "sinb", "logd"]], on="source_id", how="left"); G = G[G.V < 5].dropna(subset=["TA", "sinb", "logd"])
G["lRat"] = np.log10(G.A_LSP / G.A_puls.where(G.A_puls > 0))
z = lambda r: r["coef"] / r["se"]  # noqa
CT = ["TA", "logd", "sinb"]
Q1 = st.ols(G[np.isfinite(G.A_LSP)], "lAl", ["V", *CT], "V"); Q2 = st.ols(G[np.isfinite(G.lRat)], "lRat", ["V", *CT], "V")
vd = lambda r: "REPLICATED (METALLICITY-FREE)" if z(r) >= Z else ("NOT REPLICATED" if abs(z(r)) < 1 else "inconclusive")  # noqa
res = {"Q1": Q1, "Q2": Q2, "verdicts": {"Q1": vd(Q1), "Q2": vd(Q2)}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_n38.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("Q1", f(Q1), "Q2", f(Q2)); print(res["verdicts"])
