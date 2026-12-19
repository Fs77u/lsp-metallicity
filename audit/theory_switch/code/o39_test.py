"""PREREG39.md test (cycle 35): parallax precision. Usage: python o39_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gk = {"__file__": str(here.with_name("k35_test.py"))}
exec(compile(here.with_name("k35_test.py").read_text().split("z = lambda r:")[0], "k35", "exec"), gk)
st, gj, gz = gk["st"], gk["gj"], gk["gz"]; Z = 3.52
P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
POE = {"GALAH": lambda D: D.parallax / D.parallax_error, "DR19": lambda D: D.plx / D.e_plx, "APOGEE": lambda D: D.parallax_over_error}
z = lambda r: r["coef"] / r["se"]  # noqa
out = {}
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd); O["lPp"] = np.log10(O.P_puls)
    O["poe"] = POE[k](O); O = O[O.poe > 10]; O["lpoe"] = np.log10(O.poe)
    K = O[np.isfinite(O.lPp)].dropna(subset=["V", "sinb", "logd"])
    out[k] = st.ols(K, "E4", ["V", "TEFF", "EXT", "logd", "sinb", "lPp", "lpoe"], "V")
G = gj["G"].copy(); G["lPp"] = np.log10(G.P_puls); G = G[np.isfinite(G.lPp) & (G.parallax_over_error > 10)].copy(); G["lpoe"] = np.log10(G.parallax_over_error)
out["GaiaOnly"] = st.ols(G, "E4", ["V", "TA", "logd", "sinb", "lPp", "lpoe"], "V")
C = st.comb([out[k] for k in out]); npos = sum(1 for k in out if z(out[k]) >= 1.96)
v = "NOT A PARALLAX-ERROR EFFECT" if (C["sig"] >= Z and npos >= 2) else ("PARALLAX-ERROR EFFECT" if abs(C["sig"]) < 1 else "partly")
res = {"per_sample": out, "R1": C, "npos": npos, "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_o39.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print({k: f(r) for k, r in out.items()}); print("R1 %+.4f±%.4f z%+.2f npos %d -> %s" % (C["coef"], C["se"], C["sig"], npos, v))
