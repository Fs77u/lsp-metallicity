"""PREREG23.md tests (cycle 19): GSP-Spec ANN [M/H]. Usage: python y23_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
go = {"__file__": str(here.with_name("o12_test.py"))}; exec(compile(here.with_name("o12_test.py").read_text().split("newpool =")[0], "o12", "exec"), go)
st, P, inp = go["st"], go["P"], Path(argv[2]); Z = 3.43
A = pd.concat([pd.read_parquet(inp / "ann_lspgc.parquet"), pd.read_parquet(inp / "ann_apogee_lspgc.parquet")]).drop_duplicates("source_id")
A = A[np.isfinite(A.mh_gspspec_ann)]
ann = dict(zip(A.source_id.astype(np.int64), A.mh_gspspec_ann)); wid = dict(zip(A.source_id.astype(np.int64), A.mh_gspspec_ann_upper - A.mh_gspspec_ann_lower))
DR4 = {"GALAH": "source_id", "DR19": "sid", "APOGEE": "source_id"}
for k, D in P.items():
    D = D[D[go["KC"][k]].abs() < 50].copy(); i = D[DR4[k]].astype(np.int64)
    D["ANN"] = i.map(ann); D["ANNw"] = i.map(wid)
    if k == "GALAH":
        D["orich"] = (D.flag_c_fe == 0) & (D.flag_o_fe == 0) & ((D.c_fe - D.o_fe) <= 0.2)
    elif k == "DR19":
        D["orich"] = D.c_h.notna() & D.o_h.notna() & ((D.c_h - D.o_h) <= 0.2)
    else:
        D["orich"] = True
    P[k] = D
OUT = {"Y1_KW4": ("E4", ["TEFF", "EXT"], lambda D: D[D.orich].dropna(subset=["E4"])),
       "Y2_lALSP": ("lAl", [], lambda D: D[np.isfinite(D.A_LSP)]),
       "Y3_lApuls": ("lAp", [], lambda D: D.assign(lAp=np.log10(D.Ap.where(D.Ap > 0))).dropna(subset=["lAp"]))}
def run(narrow):
    res = {}
    for yn, (ycol, ctl, sel) in OUT.items():
        per = {}
        for k, D in P.items():
            d = sel(D).dropna(subset=["ANN", *ctl])
            if narrow:
                d = d[d.ANNw < 0.2]
            per[k] = {"met": st.ols(d.assign(MM=d.ANN), ycol, ["MM", *ctl], "MM"), "xp_same": st.ols(d, ycol, ["M", *ctl], "M")}
        C = {}
        for key in ("met", "xp_same"):
            rs = [per[k][key] for k in per]; c = st.comb(rs); c["per_survey"] = {k: per[k][key] for k in per}; C[key] = c
        z = C["met"]["sig"]; zs = {k: per[k]["met"]["coef"] / per[k]["met"]["se"] for k in per}
        nneg = sum(1 for v in zs.values() if v <= -1.96)
        v = "SURVIVES" if (z <= -Z and nneg >= 2) else ("NOT SEEN" if abs(z) < 1 and abs(C["xp_same"]["coef"]) >= 3 * C["met"]["se"] else "inconclusive")
        res[yn] = {"combined": C, "per_survey_z": zs, "n_surveys_neg_p05": nneg, "ratio_ann_over_xp": C["met"]["coef"] / C["xp_same"]["coef"], "verdict": v}
    return res
R = {"prereg_all_ANN": run(False), "descriptive_narrow_ANN_lt0.2": run(True)}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_y23.json").write_text(json.dumps(R, indent=1, default=float))
for lab, RR in R.items():
    print("==", lab)
    for yn, r in RR.items():
        C = r["combined"]
        print(" %-10s ANN %+.3f±%.3f z%+.1f n=%s | XP same %+.3f±%.3f | ratio %.2f | %s" % (yn, C["met"]["coef"], C["met"]["se"], C["met"]["sig"],
              {k: v["n"] for k, v in C["met"]["per_survey"].items()}, C["xp_same"]["coef"], C["xp_same"]["se"], r["ratio_ann_over_xp"], r["verdict"]))
        print("     per-survey z:", {k: round(v, 1) for k, v in r["per_survey_z"].items()})
