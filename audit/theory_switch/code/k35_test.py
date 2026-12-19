"""PREREG35.md test (cycle 31): kinematic dust gradient at fixed pulsation period. Usage: python k35_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gj = {"__file__": str(here.with_name("j34_test.py"))}
exec(compile(here.with_name("j34_test.py").read_text().split("\nK1 = st.ols")[0], "j34", "exec"), gj)
gz = {"__file__": str(here.with_name("z24_test.py"))}
exec(compile(here.with_name("z24_test.py").read_text().split("per, Ds, rs = {}, [], []")[0], "z24", "exec"), gz)
st = gj["st"]; Z = 3.51
P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
z = lambda r: r["coef"] / r["se"]  # noqa
out = {}
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd); O["lPp"] = np.log10(O.P_puls)
    K = O[np.isfinite(O.lPp)].dropna(subset=["V", "sinb", "logd"])
    ct = ["TEFF", "EXT", "logd", "sinb"]
    out[k] = {"with_P": st.ols(K, "E4", ["V", *ct, "lPp"], "V"), "without_P": st.ols(K, "E4", ["V", *ct], "V"), "lPp_coef": st.ols(K, "E4", ["V", *ct, "lPp"], "lPp")}
G = gj["G"].copy(); G["lPp"] = np.log10(G.P_puls); G = G[np.isfinite(G.lPp)]
ct = ["TA", "logd", "sinb"]
out["GaiaOnly"] = {"with_P": st.ols(G, "E4", ["V", *ct, "lPp"], "V"), "without_P": st.ols(G, "E4", ["V", *ct], "V"), "lPp_coef": st.ols(G, "E4", ["V", *ct, "lPp"], "lPp")}
C = st.comb([out[k]["with_P"] for k in out]); npos = sum(1 for k in out if z(out[k]["with_P"]) >= 1.96)
v = "SURVIVES AT FIXED PERIOD" if (C["sig"] >= Z and npos >= 2) else ("REMOVED BY PERIOD" if abs(C["sig"]) < 1 else "partly")
res = {"per_sample": out, "L1": C, "npos": npos, "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_k35.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
for k, o in out.items():
    print(k, "with P", f(o["with_P"]), "| without", f(o["without_P"]), "| logP coef", f(o["lPp_coef"]))
print("L1 %+.4f±%.4f z%+.2f npos %d -> %s" % (C["coef"], C["se"], C["sig"], npos, v))
