"""PREREG46.md tests (cycle 42): LSP-dominant fraction vs kinematics, four samples. Usage: python v46_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gk = {"__file__": str(here.with_name("k35_test.py"))}
exec(compile(here.with_name("k35_test.py").read_text().split("z = lambda r:")[0], "k35", "exec"), gk)
st, gz = gk["st"], gk["gz"]; Z = 3.54
P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
POE = {"GALAH": lambda D: D.parallax / D.parallax_error, "DR19": lambda D: D.plx / D.e_plx, "APOGEE": lambda D: D.parallax_over_error}
z = lambda r: r["coef"] / r["se"]  # noqa
def ys(O, ap):
    O = O.copy(); has = np.isfinite(O.A_LSP); O["has"] = has.astype(float); O["dom"] = (has & (O.A_LSP > O[ap].fillna(0))).astype(float); return O
a, b = {}, {}
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd)
    O["poe"] = POE[k](O); O = O[O.poe > 10]; O["lpoe"] = np.log10(O.poe); O = ys(O.dropna(subset=["V", "sinb", "logd"]), "Ap")
    ct = ["V", "TEFF", "logd", "sinb", "lpoe"]; a[k] = st.ols(O, "dom", ct, "V"); b[k] = st.ols(O, "has", ct, "V")
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
G = gn["G"].copy(); G = G[G.parallax_over_error > 10].copy(); G["lpoe"] = np.log10(G.parallax_over_error); G = ys(G, "A_puls")
ct = ["V", "TA", "logd", "sinb", "lpoe"]; a["GaiaOnly"] = st.ols(G, "dom", ct, "V"); b["GaiaOnly"] = st.ols(G, "has", ct, "V")
def verdict(R):
    C = st.comb([R[k] for k in R]); npos = sum(1 for k in R if z(R[k]) >= 1.96); nneg = sum(1 for k in R if z(R[k]) <= -1.96)
    v = ("FRACTION RISES IN KINEMATICALLY HOT STARS" if (C["sig"] >= Z and npos >= 2) else ("FRACTION FALLS" if (C["sig"] <= -Z and nneg >= 2) else ("NO CHANGE" if abs(C["sig"]) < 1 else "inconclusive")))
    return C, v
ca, va = verdict(a); cb, vb = verdict(b)
res = {"D46a": a, "D46b": b, "comb": {"D46a": ca, "D46b": cb}, "verdicts": {"D46a": va, "D46b": vb}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_v46.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("D46a dom", {k: f(r) for k, r in a.items()}, "comb %+.4f±%.4f z%+.2f" % (ca["coef"], ca["se"], ca["sig"]))
print("D46b has", {k: f(r) for k, r in b.items()}, "comb %+.4f±%.4f z%+.2f" % (cb["coef"], cb["se"], cb["sig"])); print(res["verdicts"])
