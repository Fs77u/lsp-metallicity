"""PREREG10 (Parts A, B) and PREREG11 tests (cycle 7). Usage: python c7_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv)
src = Path(__file__).with_name("v9_test.py").read_text().split("OUT = {")[0]
g = {"__file__": str(Path(__file__).with_name("v9_test.py"))}; exec(compile(src, "v9_loaders", "exec"), g)
st, P, K = g["st"], g["P"], g["K"]
from astropy.coordinates import SkyCoord
import astropy.units as u
Kb = SkyCoord(ra=K.ra.values * u.deg, dec=K.dec.values * u.deg).galactic.b.deg
sinb = dict(zip(K.sid.astype(np.int64), np.abs(np.sin(np.radians(Kb))))); logd = dict(zip(K.sid.astype(np.int64), np.log10(1 / K.parallax)))
DR3 = g["DR3"]
for k, D in P.items():
    D["sinb"] = D[DR3[k]].astype(np.int64).map(sinb); D["logd"] = D[DR3[k]].astype(np.int64).map(logd)
OUT = {"G1_logratio": ("lRat", [], lambda D: D.dropna(subset=["lRat"])), "G2_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)]),
       "G3_lApuls": ("lAp", [], lambda D: D.dropna(subset=["lAp"])), "G4_E": ("E", ["TEFF", "EXT"], lambda D: D.dropna(subset=["E", "TEFF", "EXT"]))}
def comb(per, key):
    rs = [per[k][key] for k in per]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; return c
res = {"A": {}, "B": {}, "P11": {}}
ZA = ZB = Z11a = 3.23; Z11 = 3.28
for yn, (ycol, ctl, sel) in OUT.items():
    perA, per11 = {}, {}
    for k, D in P.items():
        d = sel(D).dropna(subset=["sinb", "logd"])
        perA[k] = {"R": st.ols(d, ycol, ["V", *ctl, "logd", "sinb"], "V")}
        d2 = sel(D)
        per11[k] = {"bM": st.ols(d2, ycol, ["M", "V", *ctl], "M"), "bV": st.ols(d2, ycol, ["M", "V", *ctl], "V"), "O": st.ols(d2, ycol, ["M", *ctl], "M")}
    CA = comb(perA, "R")
    vA = "SURVIVES" if CA["sig"] >= ZA else ("FAILS" if abs(CA["sig"]) < 1 else "INCONCLUSIVE")
    res["A"][yn] = {"per_survey": perA, "combined": CA, "verdict": vA}
    C = {k2: comb(per11, k2) for k2 in ("bM", "bV", "O")}
    v = {"metallicity_effect": bool(np.sign(C["bM"]["coef"]) == np.sign(C["O"]["coef"]) and abs(C["bM"]["sig"]) >= Z11),
         "age_mass_effect": bool(C["bV"]["sig"] >= Z11)}
    res["P11"][yn] = {"per_survey": per11, "combined": C, "verdicts": v}
# Part B: APOGEE astroNN age
A = P["APOGEE"].copy(); A["lage"] = np.log10(A.nn_age_lowess_correct.where(A.nn_age_lowess_correct > 0))
for yn, (ycol, ctl, sel) in OUT.items():
    ctlB = ["TEFF", "AK_TARG"] if yn == "G4_E" else []
    d = sel(A).dropna(subset=["lage", *ctlB])
    wM = st.ols(d, ycol, ["M", "lage", *ctlB], "M"); wA = st.ols(d, ycol, ["M", "lage", *ctlB], "lage"); woM = st.ols(d, ycol, ["M", *ctlB], "M")
    zM = wM["coef"] / wM["se"]; zA = wA["coef"] / wA["se"]
    v = ("METALLICITY ITSELF" if np.sign(wM["coef"]) == np.sign(woM["coef"]) and abs(zM) >= ZB else
         ("AGE ABSORBS IT" if abs(zM) < 1 and abs(zA) >= ZB else "INCONCLUSIVE"))
    res["B"][yn] = {"M_with_age": wM, "age_coef": wA, "M_without_age": woM, "corr_M_lage": float(np.corrcoef(d.M, d.lage)[0, 1]), "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_c7.json").write_text(json.dumps(res, indent=1, default=float))
pr = lambda c: "%+.3f±%.3f z%+.1f %s" % (c["coef"], c["se"], c["coef"] / c["se"], [round(x, 1) for x in c.get("per_survey_z", [])])  # noqa
print("== Part A (V slope with log d, |sin b|)")
for yn in OUT: print(yn, pr(res["A"][yn]["combined"]), res["A"][yn]["verdict"])
print("== PREREG11 (joint M + V)")
for yn in OUT:
    C = res["P11"][yn]["combined"]; print(yn, "bM", pr(C["bM"]), "| bV", pr(C["bV"]), "| O", pr(C["O"]), res["P11"][yn]["verdicts"])
print("== Part B (APOGEE astroNN age)")
for yn in OUT:
    r = res["B"][yn]; print(yn, "M|age", pr(r["M_with_age"]), "age", pr(r["age_coef"]), "M alone", pr(r["M_without_age"]), "r=%.2f" % r["corr_M_lage"], r["verdict"], "n", r["M_with_age"]["n"])
