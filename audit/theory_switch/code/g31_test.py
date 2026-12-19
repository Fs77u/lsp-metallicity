"""PREREG31.md tests (cycle 27): RVS S/N halves. Usage: python g31_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__); inp = Path(argv[2])
gy = {"__file__": str(here.with_name("y23_test.py"))}
exec(compile(here.with_name("y23_test.py").read_text().split("OUT = {")[0], "y23", "exec"), gy)
ga = {"__file__": str(here.with_name("a25_test.py"))}
exec(compile(here.with_name("a25_test.py").read_text().split("def tests(D):\n    return {\"A1\"")[0], "a25", "exec"), ga)
st, P, A, DR4 = gy["st"], gy["P"], gy["A"], gy["DR4"]; Z = 3.49
tmap = dict(zip(A.source_id.astype(np.int64), A.teff_gspspec_ann))
S = pd.read_parquet(inp / "rvs_snr.parquet"); smap = dict(zip(S.source_id.astype(np.int64), S.rvs_spec_sig_to_noise))
samples = {}
for k, D in P.items():
    D = D.dropna(subset=["ANN"]).copy(); i = D[DR4[k]].astype(np.int64); D["TA"] = i.map(tmap) / 1000.0; D["SN"] = i.map(smap)
    D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); samples[k] = D.dropna(subset=["TA", "SN"])
G = ga["G"].dropna(subset=["teff_gspspec_ann"]).copy(); G["ANN"] = G.M; G["TA"] = G.teff_gspspec_ann / 1000.0; G["SN"] = G.source_id.astype(np.int64).map(smap)
samples["GaiaOnly"] = G.dropna(subset=["SN"])
z = lambda r: r["coef"] / r["se"]  # noqa
def halves(D, ycol, sel):
    d = sel(D); med = d.SN.median()
    return {"hi": st.ols(d[d.SN > med], ycol, ["ANN", "TA"], "ANN"), "lo": st.ols(d[d.SN <= med], ycol, ["ANN", "TA"], "ANN"), "median_SN": float(med)}
LSP = lambda D: D[np.isfinite(D.A_LSP)]  # noqa
PUL = lambda D: D.dropna(subset=["lAp"])  # noqa
res = {"LSP": {k: halves(D, "lAl", LSP) for k, D in samples.items()}, "PULS": {k: halves(D, "lAp", PUL) for k, D in samples.items()}}
h, l = res["PULS"]["APOGEE"]["hi"], res["PULS"]["APOGEE"]["lo"]
v1 = "FLIP GONE AT HIGH S/N" if (z(h) < 1.96 and z(l) >= 1.96) else ("FLIP AT BOTH" if (z(h) >= 1.96 and z(l) >= 1.96) else "unclear")
C = st.comb([res["LSP"][k]["hi"] for k in samples]); nneg = sum(1 for k in samples if z(res["LSP"][k]["hi"]) <= -1.96)
v2 = "LSP TREND ON HIGH-S/N ANN" if (C["sig"] <= -Z and nneg >= 3) else "not shown"
res["H2_combined"] = C; res["H2_nneg"] = nneg; res["verdicts"] = {"H1": v1, "H2": v2}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_g31.json").write_text(json.dumps(res, indent=1, default=float))
f = lambda r: "%+.3f±%.3f z%+.1f n%d" % (r["coef"], r["se"], z(r), r["n"])  # noqa
for y in ("LSP", "PULS"):
    for k, r in res[y].items():
        print(y, k, "medSN %.0f" % r["median_SN"], "hi", f(r["hi"]), "lo", f(r["lo"]))
print("H2 combined %+.3f±%.3f z%+.2f nneg %d" % (C["coef"], C["se"], C["sig"], nneg)); print(res["verdicts"])
