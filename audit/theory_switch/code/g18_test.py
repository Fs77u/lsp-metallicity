"""PREREG18.md tests (cycle 14, radial gradient instrument). Usage: python g18_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P = go["st"], go["P"]; Z = 3.38
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric
PLX = {"GALAH": "parallax", "DR19": "plx", "APOGEE": "parallax"}
Q = {}
for k, D in P.items():
    D = D[D[go["KC"][k]].abs() < 50].copy(); D = D[D[PLX[k]] > 0]
    ra, dec = (D.RA, D.DEC) if k == "APOGEE" else (D.ra, D.dec)
    c = SkyCoord(ra=ra.to_numpy() * u.deg, dec=dec.to_numpy() * u.deg, distance=(1 / D[PLX[k]].to_numpy()) * u.kpc)
    g = c.transform_to(Galactocentric()); D["Rg"] = np.hypot(g.x.to(u.kpc).value, g.y.to(u.kpc).value); D["absZ"] = np.abs(g.z.to(u.kpc).value)
    D["logd"] = np.log10(1 / D[PLX[k]]); D["sinb"] = np.abs(np.sin(np.radians(c.galactic.b.deg)))
    if k == "GALAH":
        orich = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        orich = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        orich = pd.Series(True, index=D.index)
    D["orich"] = orich; Q[k] = D
OUT = {"G1_KW4": ("E4", ["TEFF", "EXT"], lambda D: D[D.orich].dropna(subset=["E4"])), "G2_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)])}
res = {}
for yn, (ycol, ctl, sel) in OUT.items():
    per = {}
    for k, D in Q.items():
        d = sel(D); cc = ["logd", "absZ", "sinb", *ctl]
        per[k] = {"R": st.ols(d, ycol, ["Rg", *cc], "Rg"), "F": st.ols(d, "M", ["Rg", *cc], "Rg"), "O": st.ols(d, ycol, ["M", *ctl], "M")}
    C = {}
    for key in ("R", "F", "O"):
        rs = [per[k][key] for k in per]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
    Rp = C["O"]["coef"] * C["F"]["coef"]
    if C["F"]["sig"] > -Z:
        v = "test not possible"
    elif C["R"]["sig"] >= Z:
        v = "REAL RADIAL GRADIENT"
    elif abs(C["R"]["sig"]) < 1 and abs(Rp) / C["R"]["se"] >= 3:
        v = "not seen"
    else:
        v = "inconclusive"
    res[yn] = {"per_survey": per, "combined": C, "R_pred": Rp, "IV": C["R"]["coef"] / C["F"]["coef"], "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_g18.json").write_text(json.dumps(res, indent=1, default=float))
for yn in OUT:
    r = res[yn]; C = r["combined"]
    print("%-9s F %+.4f±%.4f z%+.1f %s | R %+.4f±%.4f z%+.1f %s | R_pred %+.4f | O %+.3f | IV %+.2f | %s" % (yn, C["F"]["coef"], C["F"]["se"], C["F"]["sig"],
          [round(x, 1) for x in C["F"]["per_survey_z"]], C["R"]["coef"], C["R"]["se"], C["R"]["sig"], [round(x, 1) for x in C["R"]["per_survey_z"]], r["R_pred"], C["O"]["coef"], r["IV"], r["verdict"]))
