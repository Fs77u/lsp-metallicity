"""PREREG12.md tests (cycle 8). Usage: python o12_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv)
src = Path(__file__).with_name("h4_test.py").read_text().split("def run(met):")[0]
g = {"__file__": str(Path(__file__).with_name("h4_test.py"))}; exec(compile(src, "h4_loaders", "exec"), g)
st, SV, inp = g["st"], g["SV"], Path(argv[2]); Z = 3.30
old = set(pd.read_csv(inp / "lpv_allwise.csv.gz", usecols=["source_id"]).source_id.astype(np.int64))
AW = pd.read_parquet(inp / "allwise_dr3.parquet").drop_duplicates("sid")
def ok(band):  # band index 2 for W3, 3 for W4
    return AW.ph_qual.str[band].isin(["A", "B"]) & (AW.cc_flags.str[band] == "0")
w3 = dict(zip(AW.sid[ok(2)].astype(np.int64), AW.w3mpro[ok(2)])); w4 = dict(zip(AW.sid[ok(3)].astype(np.int64), AW.w4mpro[ok(3)]))
DR3 = {"GALAH": "sid", "DR19": "sid", "APOGEE": "GAIAEDR3_SOURCE_ID"}; OLDID = {"GALAH": "source_id", "DR19": "sid", "APOGEE": "source_id"}
KC = {"GALAH": "ks_m", "DR19": "k_mag", "APOGEE": "K"}; EXT = {"GALAH": "ebv", "DR19": "ebv", "APOGEE": "AK_TARG"}
P = {}
for k, D in SV.items():
    D = D.dropna(subset=["XP", "MKs", "TEFF"]).copy(); D["M"] = D.XP; D["EXT"] = D[EXT[k]].astype(float)
    i3 = D[DR3[k]].astype(np.int64)
    D["E3"] = D[KC[k]] - i3.map(w3); D["E4"] = D[KC[k]] - i3.map(w4)
    D["new"] = ~D[OLDID[k]].astype(np.int64).isin(old)
    D["Atot"] = np.fmax(D.A_LSP.fillna(0), D.Ap.fillna(0)); D["lA"] = np.log10(D.Atot.where(D.Atot > 0))
    P[k] = D.dropna(subset=["EXT"])
newpool = pd.concat([P[k][P[k].new].dropna(subset=["E3", "lA"]).lA for k in P])
med = float(newpool.median()); q = np.quantile(newpool, [1 / 3, 2 / 3])
out = {}
for k, D in P.items():
    N3 = D[D.new].dropna(subset=["E3"]); N3a = N3.dropna(subset=["lA"]).assign(lAc=lambda x: x.lA - med); N3a["MxA"] = N3a.M * N3a.lAc
    A4 = D.dropna(subset=["E4"])
    out[k] = {"n_new_E3": int(len(N3)), "n_E4": int(len(A4)),
              "O1": st.ols(N3, "E3", ["M", "TEFF", "EXT"], "M"), "O2": st.ols(A4, "E4", ["M", "TEFF", "EXT"], "M"),
              "O3": st.ols(N3a, "E3", ["M", "TEFF", "EXT", "lAc", "MxA"], "MxA"),
              "O4": st.ols(N3a[N3a.lA < q[0]], "E3", ["M", "TEFF", "EXT"], "M"),
              "O4_mid": st.ols(N3a[(N3a.lA >= q[0]) & (N3a.lA < q[1])], "E3", ["M", "TEFF", "EXT"], "M"),
              "O4_high": st.ols(N3a[N3a.lA >= q[1]], "E3", ["M", "TEFF", "EXT"], "M"),
              "W3_all_old_and_new": st.ols(D.dropna(subset=["E3"]), "E3", ["M", "TEFF", "EXT"], "M")}
C = {}
for key in ("O1", "O2", "O3", "O4", "O4_mid", "O4_high", "W3_all_old_and_new"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
v = {"O1": "REPLICATED" if C["O1"]["sig"] <= -Z else ("NOT REPLICATED" if abs(C["O1"]["sig"]) < 1 else "inconclusive"),
     "O2": "DUST CONTINUUM SHOWS IT" if C["O2"]["sig"] <= -Z else ("absent" if abs(C["O2"]["sig"]) < 1 else "inconclusive"),
     "O3": "DUST-LIKE" if C["O3"]["sig"] <= -Z else "not shown", "O4": "PHOTOSPHERIC PART PRESENT" if C["O4"]["sig"] <= -Z else "not shown"}
res = {"median_lA_new": med, "tercile_edges_new": q.tolist(), "per_survey": out, "combined": C, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_o12.json").write_text(json.dumps(res, indent=1, default=float))
print({k: (out[k]["n_new_E3"], out[k]["n_E4"]) for k in out}, "edges", q, "med", med)
for h, c in C.items():
    print("%-20s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print(v)
