"""PREREG37.md tests (cycle 33): flag-clean ANN (F1). Usage: python m37_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__); inp = Path(argv[2])
gg = {"__file__": str(here.with_name("g31_test.py"))}
exec(compile(here.with_name("g31_test.py").read_text().split("z = lambda r:")[0], "g31", "exec"), gg)
st, samples = gg["st"], gg["samples"]; Z = 3.52
F = pd.concat([pd.read_parquet(inp / "ann_lspgc.parquet")[["source_id", "flags_gspspec_ann"]], pd.read_parquet(inp / "ann_apogee_lspgc.parquet")[["source_id", "flags_gspspec_ann"]],
               pd.read_parquet(inp / "gaiaonly_annflag.parquet")]).drop_duplicates("source_id")
F["F1"] = F.flags_gspspec_ann.astype(str).map(lambda s: s not in ("", "nan", "None") and ("2" not in s) and ("3" not in s))
f1 = dict(zip(F.source_id.astype(np.int64), F.F1))
DR4 = dict(gg["DR4"], GaiaOnly="source_id")
z = lambda r: r["coef"] / r["se"]  # noqa
S1 = {k: D[D[DR4[k]].astype(np.int64).map(f1).fillna(False).astype(bool)] for k, D in samples.items()}
def hi(d):
    return d[d.SN > d.SN.median()]
P1 = {k: st.ols(hi(D[np.isfinite(D.A_LSP)]), "lAl", ["ANN", "TA"], "ANN") for k, D in S1.items()}
P2 = {}
for k, D in S1.items():
    d = D.dropna(subset=["E4"]) if k == "GaiaOnly" else D[D.orich].dropna(subset=["E4", "EXT"])
    P2[k] = st.ols(hi(d), "E4", ["ANN", "TA"] + ([] if k == "GaiaOnly" else ["EXT"]), "ANN")
# P3: k35 machinery restricted to F1, plus ANN
gk = {"__file__": str(here.with_name("k35_test.py"))}
exec(compile(here.with_name("k35_test.py").read_text().split("z = lambda r:")[0], "k35", "exec"), gk)
gz, gj = gk["gz"], gk["gj"]; P, DR3, vmap, sinb, logd = gz["P"], gz["DR3"], gz["vmap"], gz["sinb"], gz["logd"]
P3 = {}
for k, D in P.items():
    O = D[D.orich].dropna(subset=["E4", "ANN"]).copy(); i = O[DR3[k]].astype(np.int64)
    O["V"] = i.map(vmap); O.loc[O.V >= 5, "V"] = np.nan; O["sinb"] = i.map(sinb); O["logd"] = i.map(logd); O["lPp"] = np.log10(O.P_puls)
    O = O[O[gg["DR4"][k]].astype(np.int64).map(f1).fillna(False).astype(bool)]
    K = O[np.isfinite(O.lPp)].dropna(subset=["V", "sinb", "logd"])
    P3[k] = st.ols(K, "E4", ["V", "TEFF", "EXT", "logd", "sinb", "lPp", "ANN"], "V")
G = gj["G"].copy(); G["lPp"] = np.log10(G.P_puls); G = G[np.isfinite(G.lPp)]; G = G[G.source_id.astype(np.int64).map(f1).fillna(False).astype(bool)]
P3["GaiaOnly"] = st.ols(G, "E4", ["V", "TA", "logd", "sinb", "lPp", "ANN"], "V")
def comb(R, sign):
    C = st.comb([R[k] for k in R]); n = sum(1 for k in R if sign * z(R[k]) >= 1.96); return C, n
c1, n1 = comb(P1, -1); c2, n2 = comb(P2, -1); c3, n3 = comb(P3, +1)
v = {"P1": "STILL NEGATIVE ON F1" if (c1["sig"] <= -Z and n1 >= 3) else ("GONE ON F1" if abs(c1["sig"]) < 1 else "weaker"),
     "P2": "DUST TREND ON F1" if (c2["sig"] <= -Z and n2 >= 2) else ("NOT SEEN" if abs(c2["sig"]) < 1 else "inconclusive"),
     "P3": "KINEMATIC GRADIENT NOT EXPLAINED BY F1 METALLICITY" if (c3["sig"] >= Z and n3 >= 2) else ("EXPLAINED" if abs(c3["sig"]) < 1 else "partly")}
res = {"F1_counts": {k: int(len(D)) for k, D in S1.items()}, "P1": P1, "P2": P2, "P3": P3, "comb": {"P1": c1, "P2": c2, "P3": c3}, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_m37.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
print("F1 counts", res["F1_counts"])
for nm, R, c, n in (("P1", P1, c1, n1), ("P2", P2, c2, n2), ("P3", P3, c3, n3)):
    print(nm, {k: f(r) for k, r in R.items()}); print("   comb %+.4f±%.4f z%+.2f n_sig %d" % (c["coef"], c["se"], c["sig"], n))
print(v)
