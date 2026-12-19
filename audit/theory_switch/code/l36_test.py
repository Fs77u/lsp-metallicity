"""PREREG36.md test (cycle 32): kinematic dust gradient in 6 < R < 11 kpc. Usage: python l36_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gk = {"__file__": str(here.with_name("k35_test.py"))}
src = here.with_name("k35_test.py").read_text()
exec(compile(src.split("z = lambda r:")[0], "k35", "exec"), gk)
st, gj, gz = gk["st"], gk["gj"], gk["gz"]; Z = 3.51
g9 = gz["gc7"]["g"]; rmap = dict(zip(g9["K"].sid.astype(np.int64), g9["R"]))
P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
z = lambda r: r["coef"] / r["se"]  # noqa
samp = {}
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd); O["lPp"] = np.log10(O.P_puls); O["Rg"] = i.map(rmap)
    samp[k] = (O[np.isfinite(O.lPp)].dropna(subset=["V", "sinb", "logd", "Rg"]), ["TEFF", "EXT", "logd", "sinb", "lPp"])
Kg = gj["K"].copy(); xg, yg = gj["x"], gj["y"]; Kg["Rg"] = np.hypot(xg, yg)
G = gj["G"].merge(Kg[["source_id", "Rg"]], on="source_id", how="left"); G["lPp"] = np.log10(G.P_puls); G = G[np.isfinite(G.lPp)].dropna(subset=["Rg"])
samp["GaiaOnly"] = (G, ["TA", "logd", "sinb", "lPp"])
out = {}
for k, (D, ct) in samp.items():
    A = D[(D.Rg > 6) & (D.Rg < 11)]; B = D[D.Rg <= 6]
    out[k] = {"annulus": st.ols(A, "E4", ["V", *ct], "V"), "inner": st.ols(B, "E4", ["V", *ct], "V") if len(B) > 50 else None,
              "n_annulus": int(len(A)), "n_inner": int(len(B)), "n_outer": int((D.Rg >= 11).sum())}
C = st.comb([out[k]["annulus"] for k in out]); npos = sum(1 for k in out if z(out[k]["annulus"]) >= 1.96)
v = "SURVIVES OUTSIDE THE INNER GALAXY" if (C["sig"] >= Z and npos >= 2) else ("GONE OUTSIDE THE INNER GALAXY" if abs(C["sig"]) < 1 else "partly")
res = {"per_sample": out, "N1": C, "npos": npos, "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_l36.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: ("%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])) if r else "-"  # noqa
for k, o in out.items():
    print(k, "annulus", f(o["annulus"]), "| inner", f(o["inner"]), "| n in/ann/out", o["n_inner"], o["n_annulus"], o["n_outer"])
print("N1 %+.4f±%.4f z%+.2f npos %d -> %s" % (C["coef"], C["se"], C["sig"], npos, v))
