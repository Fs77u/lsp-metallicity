"""PREREG42.md test (cycle 38). Usage: python r42_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
st, G = gn["st"], gn["G"].copy(); Z = 3.53
H = G[(G.parallax_over_error > 10) & np.isfinite(G.A_LSP)].copy(); H["lpoe"] = np.log10(H.parallax_over_error)
z = lambda r: r["coef"] / r["se"]  # noqa
X = st.ols(H, "lAl", ["V", "TA", "logd", "sinb", "lpoe"], "V")
v = "NOT A PARALLAX-ERROR EFFECT" if z(X) >= Z else ("PARALLAX-ERROR EFFECT" if abs(z(X)) < 1 else "partly")
res = {"X42": X, "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_r42.json").write_text(json.dumps(res, indent=1, default=float))
print("X42 %+.4f±%.4f z%+.1f n%d" % (X["coef"], X["se"], z(X), X["n"]), v)
