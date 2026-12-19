"""PREREG25.md tests (cycle 21): cycle-18 sample on ANN [M/H]. Usage: python a25_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv); here = Path(__file__)
gx = {"__file__": str(here.with_name("x22_test.py"))}
exec(compile(here.with_name("x22_test.py").read_text().split("def tests(D):")[0], "x22", "exec"), gx)
st, G, inp = gx["st"], gx["G"], Path(argv[2]); Z = 3.45
A = pd.read_parquet(inp / "gaiaonly_ann.parquet")
G = G.merge(A[["source_id", "mh_gspspec_ann", "teff_gspspec_ann"]], on="source_id", how="left")
G = G[np.isfinite(G.mh_gspspec_ann)].copy()
G["MG"] = G.mh_gspspec_calib; G["M"] = G.mh_gspspec_ann; G["TEFF"] = G.teff_gspspec_ann.fillna(G.teff_gspspec_calib)
G["dMG"] = G.MG - G.M; At = np.fmax(G.A_LSP.fillna(0), G.A_puls.fillna(0)); G["lAt"] = np.log10(At.where(At > 0))  # A_tot as in o12_test.py
def tests(D):
    return {"A1": st.ols(D.dropna(subset=["E4", "TEFF"]), "E4", ["M", "TEFF"], "M"),
            "A2": st.ols(D[np.isfinite(D.A_LSP)], "lAl", ["M"], "M"),
            "A3": st.ols(D.dropna(subset=["lAp"]), "lAp", ["M"], "M"),
            "A4": st.ols(D.dropna(subset=["dMG", "lAt"]), "dMG", ["lAt"], "lAt"),
            "MG_same_A1": st.ols(D.dropna(subset=["E4", "TEFF"]).assign(MM=lambda d: d.MG), "E4", ["MM", "TEFF"], "MM"),
            "MG_same_A3": st.ols(D.dropna(subset=["lAp"]).assign(MM=lambda d: d.MG), "lAp", ["MM"], "MM")}
R = {"n": int(len(G)), "all": tests(G), "half_l_0_180": tests(G[G.l < 180]), "half_l_180_360": tests(G[G.l >= 180])}
def vd(k, r):
    z = r["coef"] / r["se"]
    if k == "A4":
        return "MG READS LARGE-AMPLITUDE STARS LOW" if z <= -Z else ("NO PIPELINE DIFFERENCE" if abs(z) < 1 else "inconclusive")
    return "REPLICATED ON ANN" if z <= -Z else ("NOT SEEN ON ANN" if abs(z) < 1 else "inconclusive")
R["verdicts"] = {k: vd(k, R["all"][k]) for k in ("A1", "A2", "A3", "A4")}
R["corr_MG_ANN"] = float(np.corrcoef(G.MG, G.M)[0, 1])
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_a25.json").write_text(json.dumps(R, indent=1, default=float))
print("n", R["n"], "corr MG-ANN %.2f" % R["corr_MG_ANN"])
for part in ("all", "half_l_0_180", "half_l_180_360"):
    print(part, {k: "%+.3f±%.3f z%+.1f n%d" % (v["coef"], v["se"], v["coef"] / v["se"], v["n"]) for k, v in R[part].items()})
print(R["verdicts"])
