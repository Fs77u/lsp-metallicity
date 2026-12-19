"""PREREG5.md tests (cycle 2). Usage: python k5_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np
argv = list(sys.argv)
src = Path(__file__).with_name("h4_test.py").read_text().split("def run(met):")[0]
sys.argv = [argv[0], argv[1], argv[2], argv[3]]
g = {"__file__": str(Path(__file__).with_name("h4_test.py"))}; exec(compile(src, "h4_loaders", "exec"), g)
st, SV = g["st"], g["SV"]; Z = 2.96
JK = {"GALAH": ("j_m", "ks_m"), "DR19": ("j_mag", "k_mag"), "APOGEE": ("J", "K")}
out = {}
for k, D in SV.items():
    D = D.dropna(subset=["XP", "E", "TEFF", "MKs"]).copy(); D["M"] = D.XP
    D["L"] = np.isfinite(D.A_LSP).astype(float); D["LM"] = D.L * D.M
    D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); D["JK"] = D[JK[k][0]] - D[JK[k][1]]
    Ls = D[D.L == 1]; Lp = Ls.dropna(subset=["lAp"])
    r = {"K1_without": st.ols(Lp, "E", ["M", "TEFF"], "M"), "K1_with": st.ols(Lp, "E", ["M", "TEFF", "lAp"], "M"),
         "K1_lAp_coef": st.ols(Lp, "E", ["M", "TEFF", "lAp"], "lAp")}
    K2 = D[(D.L == 1) | (D.Ap > 0)]
    r["K2_inter"] = st.ols(K2, "E", ["M", "TEFF", "L", "LM"], "LM"); r["K2_main"] = st.ols(K2, "E", ["M", "TEFF", "L", "LM"], "M")
    r["K3"] = st.ols(Ls, "E", ["M", "TEFF", "lAl"], "lAl"); r["K3_M"] = st.ols(Ls, "E", ["M", "TEFF", "lAl"], "M")
    r["K4"] = st.ols(Ls.dropna(subset=["JK"]), "E", ["M", "JK"], "M")
    out[k] = r
C = {}
for key in ("K1_without", "K1_with", "K1_lAp_coef", "K2_inter", "K2_main", "K3", "K3_M", "K4"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
v = {}
drop = 1 - abs(C["K1_with"]["coef"]) / abs(C["K1_without"]["coef"])
v["K1"] = ("explained by pulsation" if drop >= 0.5 and abs(C["K1_with"]["sig"]) < Z else
           ("not explained" if abs(C["K1_with"]["sig"]) >= Z and drop < 0.25 else "partly"))
v["K2"] = ("LSP-specific" if C["K2_inter"]["sig"] <= -Z and abs(C["K2_main"]["sig"]) < Z else
           ("general to all LPVs" if abs(C["K2_inter"]["sig"]) < Z and C["K2_main"]["sig"] <= -Z else "undetermined"))
v["K3"] = "supported" if C["K3"]["sig"] >= Z else ("opposite" if C["K3"]["sig"] <= -Z else "not detected")
v["K4"] = "robust" if C["K4"]["sig"] <= -Z else "not robust"
res = {"per_survey": out, "combined": C, "K1_fractional_drop": drop, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_k5.json").write_text(json.dumps(res, indent=1, default=float))
for h, c in C.items():
    print("%-12s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print("K1 drop", round(drop, 3), v)
