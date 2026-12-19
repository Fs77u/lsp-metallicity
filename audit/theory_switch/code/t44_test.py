"""PREREG44.md test (cycle 40). Usage: python t44_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gk = {"__file__": str(here.with_name("k35_test.py"))}
exec(compile(here.with_name("k35_test.py").read_text().split("z = lambda r:")[0], "k35", "exec"), gk)
st, gz = gk["st"], gk["gz"]; Z = 3.53
P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
POE = {"GALAH": lambda D: D.parallax / D.parallax_error, "DR19": lambda D: D.plx / D.e_plx, "APOGEE": lambda D: D.parallax_over_error}
z = lambda r: r["coef"] / r["se"]  # noqa
out = {}
for k, D in P.items():  # O-rich and E4/ANN-finite filter exactly as o39_test.py
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd)
    O["poe"] = POE[k](O); O = O[O.poe > 10]; O["lpoe"] = np.log10(O.poe); O["lPL"] = np.log10(O.P_LSP)
    K = O[np.isfinite(O.A_LSP) & np.isfinite(O.lPL)].dropna(subset=["V", "sinb", "logd"])
    out[k] = st.ols(K, "lAl", ["V", "TEFF", "logd", "sinb", "lPL", "lpoe"], "V")
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
G = gn["G"].copy(); G = G[(G.parallax_over_error > 10) & np.isfinite(G.A_LSP)].copy(); G["lpoe"] = np.log10(G.parallax_over_error); G["lPL"] = np.log10(G.P_LSP); G = G[np.isfinite(G.lPL)]
out["GaiaOnly"] = st.ols(G, "lAl", ["V", "TA", "logd", "sinb", "lPL", "lpoe"], "V")
C = st.comb([out[k] for k in out]); npos = sum(1 for k in out if z(out[k]) >= 1.96)
v = "METALLICITY-FREE LSP-AMPLITUDE RELATION IN ALL SAMPLES" if (C["sig"] >= Z and npos >= 3) else ("NOT SEEN" if abs(C["sig"]) < 1 else "partly")
res = {"per_sample": out, "Z44": C, "npos": npos, "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_t44.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print({k: f(r) for k, r in out.items()}); print("Z44 %+.4f±%.4f z%+.2f npos %d -> %s" % (C["coef"], C["se"], C["sig"], npos, v))
