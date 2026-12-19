"""PREREG40.md tests (cycle 36): LSP share vs kinematics, Gaia-only. Usage: python p40_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
st, G = gn["st"], gn["G"].copy(); Z = 3.52
G["has"] = np.isfinite(G.A_LSP).astype(float)
G["dom"] = (np.isfinite(G.A_LSP) & (G.A_LSP > G.A_puls.fillna(0))).astype(float)
z = lambda r: r["coef"] / r["se"]  # noqa
CT = ["TA", "logd", "sinb"]
S1 = st.ols(G, "has", ["V", *CT], "V"); S2 = st.ols(G, "dom", ["V", *CT], "V")
vd = lambda r: "MORE LSP IN KINEMATICALLY HOT STARS" if z(r) >= Z else ("FEWER" if z(r) <= -Z else ("NO CHANGE" if abs(z(r)) < 1 else "inconclusive"))  # noqa
res = {"n": int(len(G)), "share_has": float(G.has.mean()), "share_dom": float(G.dom.mean()), "S1": S1, "S2": S2, "verdicts": {"S1": vd(S1), "S2": vd(S2)}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_p40.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("n", res["n"], "share has %.2f dom %.2f" % (res["share_has"], res["share_dom"]), "S1", f(S1), "S2", f(S2)); print(res["verdicts"])
