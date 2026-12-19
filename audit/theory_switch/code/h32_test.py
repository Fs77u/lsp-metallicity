"""PREREG32.md tests (cycle 28): dust / pulsation on high-S/N ANN. Usage: python h32_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gg = {"__file__": str(here.with_name("g31_test.py"))}
exec(compile(here.with_name("g31_test.py").read_text().split("z = lambda r:")[0], "g31", "exec"), gg)
st, samples = gg["st"], gg["samples"]; Z = 3.50
z = lambda r: r["coef"] / r["se"]  # noqa
def halves(d, ycol, ctl):
    med = d.SN.median()
    return {"hi": st.ols(d[d.SN > med], ycol, ["ANN", *ctl], "ANN"), "lo": st.ols(d[d.SN <= med], ycol, ["ANN", *ctl], "ANN")}
I1, I2 = {}, {}
for k, D in samples.items():
    if k == "GaiaOnly":
        d = D.dropna(subset=["E4"]); I1[k] = halves(d, "E4", ["TA"])
    else:
        d = D[D.orich].dropna(subset=["E4", "EXT"]); I1[k] = halves(d, "E4", ["TA", "EXT"])
    I2[k] = halves(D.dropna(subset=["lAp"]), "lAp", ["TA"])
def verdict(R):
    C = st.comb([R[k]["hi"] for k in R]); n = sum(1 for k in R if z(R[k]["hi"]) <= -1.96)
    v = "TREND ON HIGH-S/N ANN" if (C["sig"] <= -Z and n >= 2) else ("NOT SEEN" if abs(C["sig"]) < 1 else "inconclusive")
    return C, n, v
c1, n1, v1 = verdict(I1); c2, n2, v2 = verdict(I2)
res = {"I1": I1, "I2": I2, "I1_comb": c1, "I2_comb": c2, "verdicts": {"I1": v1, "I2": v2 + " (not blind; no discovery use)"}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_h32.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
for nm, R in (("DUST", I1), ("PULS", I2)):
    for k, r in R.items():
        print(nm, k, "hi", f(r["hi"]), "lo", f(r["lo"]))
print("I1 comb %+.3f±%.3f z%+.2f nneg %d" % (c1["coef"], c1["se"], c1["sig"], n1), "| I2 comb %+.3f±%.3f z%+.2f nneg %d" % (c2["coef"], c2["se"], c2["sig"], n2)); print(res["verdicts"])
