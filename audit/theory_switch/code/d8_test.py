"""PREREG8.md test (cycle 5): |Z| slopes with log10 distance (and extinction for K-W3) controlled.
Usage: python d8_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np
argv = list(sys.argv)
src = Path(__file__).with_name("z7_test.py").read_text().split("OUT = {")[0]
g = {"__file__": str(Path(__file__).with_name("z7_test.py"))}; exec(compile(src, "z7_loaders", "exec"), g)
st, P, beta, PLX = g["st"], g["P"], g["beta"], g["PLX"]; Z = 3.13
EXT = {"GALAH": "ebv", "DR19": "ebv", "APOGEE": "AK_TARG"}
for k, D in P.items():
    D["logd"] = np.log10(1 / D[PLX[k]]); D["EXT"] = D[EXT[k]].astype(float)
OUT = {"D1_lApuls": ("lAp", ["logd"], lambda D: D.dropna(subset=["lAp"])), "D2_lALSP": ("lAl", ["logd"], lambda D: D[np.isfinite(D.A_LSP)]),
       "D3_E": ("E", ["TEFF", "logd", "EXT"], lambda D: D.dropna(subset=["E", "TEFF", "EXT"])), "D4_dominance": ("y", ["logd"], lambda D: D)}
res = {}
for yn, (ycol, ctl, sel) in OUT.items():
    per = {}
    for k, D in P.items():
        d = sel(D).dropna(subset=ctl)
        if yn == "D4_dominance":
            r_ = beta(d, covs=("absZ", *ctl), name="absZ"); R = {"coef": r_["beta"], "se": r_["se"], "n": r_["n"]}
            l_ = beta(d, covs=("absZ", *ctl), name="logd"); Ld = {"coef": l_["beta"], "se": l_["se"]}
        else:
            R = st.ols(d, ycol, ["absZ", *ctl], "absZ"); Ld = st.ols(d, ycol, ["absZ", *ctl], "logd")
        F = st.ols(d, "M", ["absZ", *ctl], "absZ")
        per[k] = {"R": R, "F": F, "logd": Ld}
    C = {}
    for key in ("R", "F", "logd"):
        rs = [per[k][key] for k in per]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
    if C["F"]["sig"] > -Z:
        v = "test not possible"
    elif C["R"]["sig"] >= Z:
        v = "SURVIVES"
    elif abs(C["R"]["sig"]) < 1:
        v = "FAILS (selection explains it)"
    else:
        v = "INCONCLUSIVE"
    res[yn] = {"per_survey": per, "combined": C, "IV_d": C["R"]["coef"] / C["F"]["coef"], "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_d8.json").write_text(json.dumps(res, indent=1, default=float))
for yn in OUT:
    r = res[yn]; C = r["combined"]
    print("%-13s F %+.3f±%.3f z%+.1f | R %+.3f±%.3f z%+.1f %s | logd %+.3f±%.3f z%+.1f | IV %+.2f | %s" % (
        yn, C["F"]["coef"], C["F"]["se"], C["F"]["sig"], C["R"]["coef"], C["R"]["se"], C["R"]["sig"], [round(x, 1) for x in C["R"]["per_survey_z"]],
        C["logd"]["coef"], C["logd"]["se"], C["logd"]["sig"], r["IV_d"], r["verdict"]))
