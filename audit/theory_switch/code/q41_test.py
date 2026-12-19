"""PREREG41.md test (cycle 37): blending. Usage: python q41_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__); inp = Path(argv[2])
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
st, G = gn["st"], gn["G"].copy(); Z = 3.52
B = pd.read_parquet(inp / "gaiaonly_blend.parquet")
G = G.merge(B, on="source_id", how="left"); G["lexc"] = np.log10(G.phot_bp_rp_excess_factor)
C = G[(G.ipd_frac_multi_peak == 0) & np.isfinite(G.lexc) & np.isfinite(G.A_LSP)]
z = lambda r: r["coef"] / r["se"]  # noqa
B41 = st.ols(C, "lAl", ["V", "TA", "logd", "sinb", "lexc"], "V")
v = "NOT BLENDING" if z(B41) >= Z else ("BLENDING COULD EXPLAIN IT" if abs(z(B41)) < 1 else "partly")
res = {"n_clean": int(len(C)), "n_all_LSP": int(np.isfinite(G.A_LSP).sum()), "B41": B41, "lexc_coef": st.ols(C, "lAl", ["V", "TA", "logd", "sinb", "lexc"], "lexc"), "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_q41.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("clean", res["n_clean"], "of", res["n_all_LSP"], "B41", f(B41), "excess coef", f(res["lexc_coef"]), v)
