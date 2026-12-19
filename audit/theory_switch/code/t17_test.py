"""PREREG17.md tests (cycle 13). Usage: python t17_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P = go["st"], go["P"]; Z = 3.38
from astropy.coordinates import SkyCoord
import astropy.units as u
Q = {}
for k, D in P.items():
    if k == "GALAH":
        orich = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2); poe = D.parallax / D.parallax_error; plx = D.parallax
    elif k == "DR19":
        orich = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2); poe = D.plx / D.e_plx; plx = D.plx
    else:
        orich = pd.Series(True, index=D.index); poe = D.parallax_over_error; plx = D.parallax
    D = D.assign(poe=poe, plxu=plx)
    O = D[orich].dropna(subset=["E4"]).copy(); O = O[O[go["KC"][k]].abs() < 50]
    b = O.b.to_numpy() if k == "APOGEE" else SkyCoord(ra=O.ra.to_numpy() * u.deg, dec=O.dec.to_numpy() * u.deg).galactic.b.deg
    O["absZ"] = np.abs(np.sin(np.radians(b))) / O.plxu; Q[k] = O
pool = pd.concat([Q[k].lA.dropna() for k in Q]); q = np.quantile(pool, [1 / 3, 2 / 3]); out = {}
for k, O in Q.items():
    out[k] = {"T1": st.ols(O[O.poe >= 10], "E4", ["M", "TEFF", "EXT"], "M"),
              "T2_low": st.ols(O[O.lA < q[0]], "E4", ["M", "TEFF", "EXT"], "M"), "T2_high": st.ols(O[O.lA >= q[1]], "E4", ["M", "TEFF", "EXT"], "M"),
              "T3": st.ols(O[O.absZ < 0.3], "E4", ["M", "TEFF", "EXT"], "M")}
C = {}
for key in ("T1", "T2_low", "T2_high", "T3"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
v = {"T1": "SURVIVES" if C["T1"]["sig"] <= -Z else ("fails" if abs(C["T1"]["sig"]) < 1 else "inconclusive"),
     "T2": "PHOTOSPHERIC/LOW-DUST PART AT 22um" if C["T2_low"]["sig"] <= -Z else "not shown",
     "T3": "SURVIVES IN THE THIN DISC" if C["T3"]["sig"] <= -Z else "not shown"}
res = {"tercile_edges": q.tolist(), "per_survey": out, "combined": C, "verdicts": v, "T2_low_over_high": C["T2_low"]["coef"] / C["T2_high"]["coef"]}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_t17.json").write_text(json.dumps(res, indent=1, default=float))
print({k: {kk: out[k][kk]["n"] for kk in out[k]} for k in out}, q)
for h, c in C.items():
    print("%-8s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print(v, "low/high %.2f" % res["T2_low_over_high"])
