"""PREREG2.md test (frozen in commit 8b8ac7f). Usage: python age_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np
sys.argv_saved = list(sys.argv)
import importlib.util
spec = importlib.util.spec_from_file_location("st", str(Path(__file__).with_name("switch_test.py")))
sys.argv = [sys.argv[0], sys.argv_saved[1], "x", "x"]; st = importlib.util.module_from_spec(spec); spec.loader.exec_module(st)
sys.argv = sys.argv_saved
from t_common import beta  # noqa: E402

S_all, ndup = st.load_main(sys.argv[2])
G, N = S_all["GALAH"], S_all["DR19_noflag"]
G = G.assign(OFE=G.o_fe.where(G.flag_o_fe == 0)); N = N.assign(OFE=N.o_h - N.fe_h)
out = {"n_duplicates_removed_from_DR19": ndup}
R = {}
for k, D in (("GALAH", G), ("DR19_noflag", N)):
    D = D.dropna(subset=["OFE", "FE", "MKs"])
    D = D.assign(lAl=np.log10(D.Al.where(D.hasL)), lAp=np.log10(D.Ap.where(D.Ap > 0)))
    q1 = beta(D, covs=("FE", "OFE"), name="OFE"); q1fe = beta(D, covs=("FE", "OFE"), name="FE"); q1base = beta(D)
    R[k] = {"n": int(len(D)), "corr_FE_OFE": float(np.corrcoef(D.FE, D.OFE)[0, 1]),
            "Q1_theta": q1, "Q1_beta_FE_with_OFE": q1fe, "Q1_beta_FE_without_OFE": q1base,
            "Q2_OFE": st.ols(D[D.hasL], "lAl", ["FE", "OFE"], "OFE"), "Q2_FE": st.ols(D[D.hasL], "lAl", ["FE", "OFE"], "FE"),
            "Q2_FE_without": st.ols(D[D.hasL], "lAl", ["FE"], "FE"),
            "Q3_OFE": st.ols(D[D.Ap > 0], "lAp", ["FE", "OFE"], "OFE"), "Q3_FE": st.ols(D[D.Ap > 0], "lAp", ["FE", "OFE"], "FE"),
            "Q3_FE_without": st.ols(D[D.Ap > 0], "lAp", ["FE"], "FE")}
out["per_survey"] = R
L = lambda f: st.comb([f(R[k]) for k in R])  # noqa: E731
th = L(lambda r: {"coef": r["Q1_theta"]["beta"], "se": r["Q1_theta"]["se"]})
bw = L(lambda r: {"coef": r["Q1_beta_FE_with_OFE"]["beta"], "se": r["Q1_beta_FE_with_OFE"]["se"]})
bo = L(lambda r: {"coef": r["Q1_beta_FE_without_OFE"]["beta"], "se": r["Q1_beta_FE_without_OFE"]["se"]})
drop = 1 - abs(bw["coef"]) / abs(bo["coef"])
if th["sig"] >= 3 and drop >= 0.30:
    v = "AGE/MASS CONTRIBUTES"
elif th["sig"] < 1 and abs(drop) < 0.15:
    v = "METALLICITY ITSELF"
else:
    v = "INCONCLUSIVE"
q2 = L(lambda r: r["Q2_OFE"]); q3 = L(lambda r: r["Q3_OFE"])
out["combined"] = {"theta": th, "beta_FE_with_OFE": bw, "beta_FE_without_OFE": bo, "fractional_drop_of_|beta_FE|": drop,
                   "Q2_OFE": q2, "Q3_OFE": q3, "Q2_FE_with": L(lambda r: r["Q2_FE"]), "Q2_FE_without": L(lambda r: r["Q2_FE_without"]),
                   "Q3_FE_with": L(lambda r: r["Q3_FE"]), "Q3_FE_without": L(lambda r: r["Q3_FE_without"]),
                   "verdict_Q1": v, "Q2Q3_supportive": bool(q2["sig"] >= 2 and q3["sig"] >= 2)}
Path(sys.argv[3]).mkdir(parents=True, exist_ok=True)
(Path(sys.argv[3]) / "results_age.json").write_text(json.dumps(out, indent=1, default=float))
print(json.dumps(out, indent=1, default=float))
