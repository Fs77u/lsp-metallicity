"""PREREG7.md test (cycle 4, |Z| as a spectrum-free population proxy). Usage: python z7_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv)
src = Path(__file__).with_name("h4_test.py").read_text().split("def run(met):")[0]
g = {"__file__": str(Path(__file__).with_name("h4_test.py"))}; exec(compile(src, "h4_loaders", "exec"), g)
st, SV = g["st"], g["SV"]; Z = 3.08
from astropy.coordinates import SkyCoord
import astropy.units as u
from t_common import beta
PLX = {"GALAH": "parallax", "DR19": "plx", "APOGEE": "parallax"}
P = {}
for k, D in SV.items():
    D = D.dropna(subset=["XP", "MKs"]).copy()
    b = D.b.to_numpy() if k == "APOGEE" else SkyCoord(ra=D.ra.to_numpy() * u.deg, dec=D.dec.to_numpy() * u.deg).galactic.b.deg
    D["absZ"] = np.abs(np.sin(np.radians(b))) / D[PLX[k]].to_numpy(); D = D[(D.absZ > 0) & (D.absZ < 3)]
    D["M"] = D.XP; D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); P[k] = D
OUT = {"Y1_E": ("E", ["TEFF"], lambda D: D.dropna(subset=["E", "TEFF"])), "Y2_lApuls": ("lAp", [], lambda D: D.dropna(subset=["lAp"])),
       "Y3_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)]), "Y4_dominance": ("y", [], lambda D: D)}
res = {"n": {k: int(len(D)) for k, D in P.items()}, "median_absZ_kpc": {k: float(P[k].absZ.median()) for k in P}}
for yn, (ycol, ctl, sel) in OUT.items():
    per = {}
    for k, D in P.items():
        d = sel(D)
        if yn == "Y4_dominance":
            r_ = beta(d, covs=("absZ",), name="absZ"); o_ = beta(d, covs=("M",), name="M")
            R = {"coef": r_["beta"], "se": r_["se"], "n": r_["n"]}; O = {"coef": o_["beta"], "se": o_["se"]}
        else:
            R = st.ols(d, ycol, ["absZ", *ctl], "absZ"); O = st.ols(d, ycol, ["M", *ctl], "M")
        F = st.ols(d, "M", ["absZ", *ctl], "absZ")
        per[k] = {"R": R, "F": F, "O": O}
    C = {}
    for key in ("R", "F", "O"):
        rs = [per[k][key] for k in per]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
    Rp = C["O"]["coef"] * C["F"]["coef"]
    iv = C["R"]["coef"] / C["F"]["coef"]
    iv_se = abs(iv) * np.sqrt((C["R"]["se"] / C["R"]["coef"]) ** 2 + (C["F"]["se"] / C["F"]["coef"]) ** 2)
    if C["F"]["sig"] > -Z:
        v = "test not possible (first stage too weak)"
    elif np.sign(C["R"]["coef"]) == np.sign(Rp) and abs(C["R"]["sig"]) >= Z:
        v = "REAL POPULATION EFFECT"
    elif abs(C["R"]["sig"]) < 1 and abs(Rp) / C["R"]["se"] >= 3:
        v = "READOUT ARTEFACT FAVOURED"
    else:
        v = "INCONCLUSIVE"
    res[yn] = {"per_survey": per, "combined": C, "R_pred": Rp, "R_pred_over_seR": Rp / C["R"]["se"], "IV": iv, "IV_se": iv_se,
               "IV_minus_O_sigma": (iv - C["O"]["coef"]) / np.hypot(iv_se, C["O"]["se"]), "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_z7.json").write_text(json.dumps(res, indent=1, default=float))
print(res["n"], res["median_absZ_kpc"])
for yn in OUT:
    r = res[yn]; C = r["combined"]
    print("%-12s F %+.3f±%.3f (z %+.1f %s) | R %+.3f±%.3f (z %+.1f %s) | R_pred %+.3f | O %+.3f±%.3f | IV %+.2f±%.2f | %s" % (
        yn, C["F"]["coef"], C["F"]["se"], C["F"]["sig"], [round(x, 1) for x in C["F"]["per_survey_z"]], C["R"]["coef"], C["R"]["se"], C["R"]["sig"],
        [round(x, 1) for x in C["R"]["per_survey_z"]], r["R_pred"], C["O"]["coef"], C["O"]["se"], r["IV"], r["IV_se"], r["verdict"]))
