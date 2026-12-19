"""PREREG9.md test (cycle 6): kinematic population proxy. Usage: python v9_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv)
src = Path(__file__).with_name("h4_test.py").read_text().split("def run(met):")[0]
g = {"__file__": str(Path(__file__).with_name("h4_test.py"))}; exec(compile(src, "h4_loaders", "exec"), g)
st, SV, inp = g["st"], g["SV"], Path(argv[2]); Z = 3.17
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric
K = pd.read_parquet(inp / "kin_dr3.parquet").dropna(subset=["radial_velocity", "pmra", "pmdec", "parallax"])
K = K[K.parallax > 0]
c = SkyCoord(ra=K.ra.values * u.deg, dec=K.dec.values * u.deg, distance=(1 / K.parallax.values) * u.kpc,
             pm_ra_cosdec=K.pmra.values * u.mas / u.yr, pm_dec=K.pmdec.values * u.mas / u.yr, radial_velocity=K.radial_velocity.values * u.km / u.s)
gc = c.transform_to(Galactocentric())
x, y, z = gc.x.to(u.kpc).value, gc.y.to(u.kpc).value, gc.z.to(u.kpc).value
vx, vy, vz = gc.v_x.to(u.km / u.s).value, gc.v_y.to(u.km / u.s).value, gc.v_z.to(u.km / u.s).value
R = np.hypot(x, y); vR = (x * vx + y * vy) / R; vphi = -(x * vy - y * vx) / R  # disc rotation positive
K["Vpec"] = np.sqrt(vR ** 2 + (vphi - 235) ** 2 + vz ** 2) / 100.0  # per 100 km/s
vmap = dict(zip(K.sid.astype(np.int64), K.Vpec))
DR3 = {"GALAH": "sid", "DR19": "sid", "APOGEE": "GAIAEDR3_SOURCE_ID"}
EXT = {"GALAH": "ebv", "DR19": "ebv", "APOGEE": "AK_TARG"}
P = {}
for k, D in SV.items():
    D = D.dropna(subset=["XP", "MKs"]).copy(); D["V"] = D[DR3[k]].astype(np.int64).map(vmap); D = D[D.V.notna() & (D.V < 5)]
    D["M"] = D.XP; D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); D["lRat"] = np.log10(D.A_LSP / D.Ap.where(D.Ap > 0)); D["EXT"] = D[EXT[k]].astype(float)
    P[k] = D
OUT = {"G1_logratio": ("lRat", [], lambda D: D.dropna(subset=["lRat"])), "G2_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)]),
       "G3_lApuls": ("lAp", [], lambda D: D.dropna(subset=["lAp"])), "G4_E": ("E", ["TEFF", "EXT"], lambda D: D.dropna(subset=["E", "TEFF", "EXT"]))}
res = {"n_with_kin": {k: int(len(D)) for k, D in P.items()}, "median_Vpec_kms": {k: float(100 * P[k].V.median()) for k in P}}
for yn, (ycol, ctl, sel) in OUT.items():
    per = {}
    for k, D in P.items():
        d = sel(D)
        per[k] = {"R": st.ols(d, ycol, ["V", *ctl], "V"), "F": st.ols(d, "M", ["V", *ctl], "V"), "O": st.ols(d, ycol, ["M", *ctl], "M")}
    C = {}
    for key in ("R", "F", "O"):
        rs = [per[k][key] for k in per]; cc = st.comb(rs); cc["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = cc
    Rp = C["O"]["coef"] * C["F"]["coef"]
    if C["F"]["sig"] > -Z:
        v = "test not possible"
    elif np.sign(C["R"]["coef"]) == np.sign(Rp) and abs(C["R"]["sig"]) >= Z:
        v = "REAL POPULATION EFFECT"
    elif abs(C["R"]["sig"]) < 1 and abs(Rp) / C["R"]["se"] >= 3:
        v = "NOT SEEN KINEMATICALLY"
    else:
        v = "INCONCLUSIVE"
    res[yn] = {"per_survey": per, "combined": C, "R_pred": Rp, "R_pred_over_seR": Rp / C["R"]["se"], "IV": C["R"]["coef"] / C["F"]["coef"], "verdict": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_v9.json").write_text(json.dumps(res, indent=1, default=float))
print(res["n_with_kin"], res["median_Vpec_kms"])
for yn in OUT:
    r = res[yn]; C = r["combined"]
    print("%-12s F %+.3f±%.3f z%+.1f | R %+.3f±%.3f z%+.1f %s | R_pred %+.3f (%.1f se) | O %+.3f | IV %+.2f | %s" % (
        yn, C["F"]["coef"], C["F"]["se"], C["F"]["sig"], C["R"]["coef"], C["R"]["se"], C["R"]["sig"], [round(x, 1) for x in C["R"]["per_survey_z"]],
        r["R_pred"], r["R_pred_over_seR"], C["O"]["coef"], r["IV"], r["verdict"]))
