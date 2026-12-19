"""PREREG45.md tests (cycle 41): blending in all four samples. Usage: python u45_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__); inp = Path(argv[2])
gk = {"__file__": str(here.with_name("k35_test.py"))}
exec(compile(here.with_name("k35_test.py").read_text().split("z = lambda r:")[0], "k35", "exec"), gk)
st, gz, gj = gk["st"], gk["gz"], gk["gj"]; Z = 3.54
P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
B = pd.concat([pd.read_parquet(inp / "surveys_blend.parquet"), pd.read_parquet(inp / "gaiaonly_blend.parquet")]).drop_duplicates("source_id")
ipd = dict(zip(B.source_id.astype(np.int64), B.ipd_frac_multi_peak)); exc = dict(zip(B.source_id.astype(np.int64), np.log10(B.phot_bp_rp_excess_factor)))
POE = {"GALAH": lambda D: D.parallax / D.parallax_error, "DR19": lambda D: D.plx / D.e_plx, "APOGEE": lambda D: D.parallax_over_error}
z = lambda r: r["coef"] / r["se"]  # noqa
A, Dd = {}, {}
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd)
    O["poe"] = POE[k](O); O = O[O.poe > 10]; O["lpoe"] = np.log10(O.poe); O["lPL"] = np.log10(O.P_LSP); O["lPp"] = np.log10(O.P_puls)
    O["ipd"] = i.loc[O.index].map(ipd); O["lexc"] = i.loc[O.index].map(exc); O = O[(O.ipd == 0) & np.isfinite(O.lexc)].dropna(subset=["V", "sinb", "logd"])
    A[k] = st.ols(O[np.isfinite(O.A_LSP) & np.isfinite(O.lPL)], "lAl", ["V", "TEFF", "logd", "sinb", "lPL", "lpoe", "lexc"], "V")
    Dd[k] = st.ols(O[np.isfinite(O.lPp)], "E4", ["V", "TEFF", "EXT", "logd", "sinb", "lPp", "lpoe", "lexc"], "V")
gn = {"__file__": str(here.with_name("n38_test.py"))}
exec(compile(here.with_name("n38_test.py").read_text().split("\nQ1 = st.ols")[0], "n38", "exec"), gn)
G = gn["G"].copy(); G = G[G.parallax_over_error > 10].copy(); G["lpoe"] = np.log10(G.parallax_over_error); G["lPL"] = np.log10(G.P_LSP); G["lPp"] = np.log10(G.P_puls)
s = G.source_id.astype(np.int64); G["ipd"] = s.map(ipd); G["lexc"] = s.map(exc); G = G[(G.ipd == 0) & np.isfinite(G.lexc)]
A["GaiaOnly"] = st.ols(G[np.isfinite(G.A_LSP) & np.isfinite(G.lPL)], "lAl", ["V", "TA", "logd", "sinb", "lPL", "lpoe", "lexc"], "V")
Dd["GaiaOnly"] = st.ols(G[np.isfinite(G.lPp)].dropna(subset=["E4"]), "E4", ["V", "TA", "logd", "sinb", "lPp", "lpoe", "lexc"], "V")
def verdict(R):
    C = st.comb([R[k] for k in R]); n = sum(1 for k in R if z(R[k]) >= 1.96)
    return C, n, ("NOT BLENDING (ALL SAMPLES)" if (C["sig"] >= Z and n >= 2) else ("BLENDING COULD EXPLAIN IT" if abs(C["sig"]) < 1 else "partly"))
ca, na, va = verdict(A); cd, nd, vd = verdict(Dd)
res = {"W45a": A, "W45b": Dd, "comb": {"W45a": ca, "W45b": cd}, "verdicts": {"W45a": va, "W45b": vd}}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_u45.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.4f±%.4f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("W45a", {k: f(r) for k, r in A.items()}, "comb %+.4f±%.4f z%+.2f n%d" % (ca["coef"], ca["se"], ca["sig"], na))
print("W45b", {k: f(r) for k, r in Dd.items()}, "comb %+.4f±%.4f z%+.2f n%d" % (cd["coef"], cd["se"], cd["sig"], nd)); print(res["verdicts"])
