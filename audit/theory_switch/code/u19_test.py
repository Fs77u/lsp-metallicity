"""PREREG19.md tests (cycle 15) + clearly labelled EXPLORATORY variant with all calibrated GSP-Spec [M/H] (no strict flags).
Usage: python u19_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P, inp = go["st"], go["P"], Path(argv[2]); Z = 3.40
S = pd.read_parquet(inp / "gspspec_dr4.parquet").drop_duplicates("sid")
strict = dict(zip(S.sid.astype(np.int64), S.mh_rvs_strict)); allm = dict(zip(S.sid.astype(np.int64), S.mh_gspspec_calib))
DR4 = {"GALAH": "source_id", "DR19": "sid", "APOGEE": "source_id"}
for k, D in P.items():
    D = D[D[go["KC"][k]].abs() < 50].copy(); i = D[DR4[k]].astype(np.int64)
    D["RVS"] = i.map(strict); D["RVSall"] = i.map(allm)
    if k == "GALAH":
        D["orich"] = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        D["orich"] = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        D["orich"] = True
    P[k] = D
OUT = {"U1_KW4": ("E4", ["TEFF", "EXT"], lambda D: D[D.orich].dropna(subset=["E4"])),
       "U3_lApuls": ("lAp", [], lambda D: D.assign(lAp=np.log10(D.Ap.where(D.Ap > 0))).dropna(subset=["lAp"])),
       "U4_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)])}
def run(mcol):
    res = {}
    for yn, (ycol, ctl, sel) in OUT.items():
        per = {}
        for k, D in P.items():
            d = sel(D).dropna(subset=[mcol])
            if len(d) < 30:
                continue
            per[k] = {"met": st.ols(d.assign(MM=d[mcol]), ycol, ["MM", *ctl], "MM"), "xp_same": st.ols(d, ycol, ["M", *ctl], "M")}
        C = {}
        for key in ("met", "xp_same"):
            rs = [per[k][key] for k in per if np.isfinite(per[k][key]["coef"])]; c = st.comb(rs); c["per_survey"] = {k: per[k][key] for k in per}; C[key] = c
        z = C["met"]["sig"]
        v = ("SURVIVES" if z <= -Z else ("NOT SEEN" if abs(z) < 1 and abs(C["xp_same"]["coef"]) >= 3 * C["met"]["se"] else "inconclusive")) if np.isfinite(z) else "no data"
        res[yn] = {"combined": C, "ratio_met_over_xp": C["met"]["coef"] / C["xp_same"]["coef"], "verdict": v}
    return res
R = {"prereg_strict_RVS": run("RVS"), "EXPLORATORY_all_calibrated_RVS": run("RVSall")}
# U2 GALAH survey [Fe/H], O-rich K-W4
G = P["GALAH"]; d = G[G.orich].dropna(subset=["E4"])
u2 = st.ols(d.assign(FEs=d.FE), "E4", ["FEs", "TEFF", "EXT"], "FEs"); u2x = st.ols(d, "E4", ["M", "TEFF", "EXT"], "M")
z2 = u2["coef"] / u2["se"]
R["U2_GALAH_FE"] = {"galah": u2, "xp_same": u2x, "verdict": "SURVIVES" if z2 <= -Z else ("NOT SEEN" if abs(z2) < 1 and abs(u2x["coef"]) >= 3 * u2["se"] else "inconclusive")}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_u19.json").write_text(json.dumps(R, indent=1, default=float))
for lab in ("prereg_strict_RVS", "EXPLORATORY_all_calibrated_RVS"):
    print("==", lab)
    for yn, r in R[lab].items():
        C = r["combined"]
        print(" %-10s met %+.3f±%.3f z%+.1f n=%s | XP same stars %+.3f±%.3f | ratio %.2f | %s" % (yn, C["met"]["coef"], C["met"]["se"], C["met"]["sig"],
              {k: v["n"] for k, v in C["met"]["per_survey"].items()}, C["xp_same"]["coef"], C["xp_same"]["se"], r["ratio_met_over_xp"], r["verdict"]))
        print("     per-survey z:", {k: round(v["coef"] / v["se"], 1) for k, v in C["met"]["per_survey"].items()})
print("U2", R["U2_GALAH_FE"])
