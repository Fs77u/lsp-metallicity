"""PREREG6.md tests (cycle 3). Usage: python n6_test.py REPO_AUDIT_DIR INPUT_DIR OUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
argv = list(sys.argv)
src = Path(__file__).with_name("h4_test.py").read_text().split("def run(met):")[0]
g = {"__file__": str(Path(__file__).with_name("h4_test.py"))}; exec(compile(src, "h4_loaders", "exec"), g)
st, SV, inp = g["st"], g["SV"], Path(argv[2]); Z = 3.02; RNG = np.random.default_rng(6)
W = pd.read_csv(inp / "lpv_allwise.csv.gz"); W = W[W.w3sigmpro.notna() & W.w1mpro.notna() & (W.cc_flags.astype(str).str.len() >= 3)]
W = W[W.cc_flags.astype(str).str[2] == "0"].drop_duplicates("source_id")
e1 = dict(zip(W.source_id.astype(np.int64), W.k_m_2mass - W.w1mpro))
P = {}
for k, D in SV.items():
    idc = "sid" if k == "DR19" else "source_id"
    D = D.dropna(subset=["XP", "E", "TEFF", "MKs"]).copy(); D["M"] = D.XP; D["E1"] = D[idc].astype(np.int64).map(e1)
    D["Atot"] = np.fmax(D.A_LSP.fillna(0), D.Ap.fillna(0)); D = D[D.Atot > 0]; D["lA"] = np.log10(D.Atot)
    D["lAp"] = np.log10(D.Ap.where(D.Ap > 0)); P[k] = D
pool = pd.concat([P[k].lA for k in P]); med = float(pool.median()); q = np.quantile(pool, [1 / 3, 2 / 3])
out = {}
for k, D in P.items():
    D = D.assign(lAc=D.lA - med); D["MxA"] = D.M * D.lAc
    r = {"N1_inter": st.ols(D, "E", ["M", "TEFF", "lAc", "MxA"], "MxA"), "N1_main": st.ols(D, "E", ["M", "TEFF", "lAc", "MxA"], "M")}
    for i, (lo, hi) in enumerate([(-9, q[0]), (q[0], q[1]), (q[1], 9)]):
        r[f"N1_tercile{i+1}"] = st.ols(D[(D.lA >= lo) & (D.lA < hi)], "E", ["M", "TEFF"], "M")
    d2 = D.dropna(subset=["E1"]); s3 = st.ols(d2, "E", ["M", "TEFF"], "M"); s1 = st.ols(d2, "E1", ["M", "TEFF"], "M"); bs = []
    for _ in range(300):
        s = d2.iloc[RNG.integers(0, len(d2), len(d2))]; bs.append(st.ols(s, "E", ["M", "TEFF"], "M")["coef"] - st.ols(s, "E1", ["M", "TEFF"], "M")["coef"])
    r["N2_E3"] = s3; r["N2_E1"] = s1; r["N2_diff"] = {"coef": s3["coef"] - s1["coef"], "se": float(np.nanstd(bs))}
    L0 = D[(D.Ap == 0) & np.isfinite(D.A_LSP)]; r["N3"] = st.ols(L0, "E", ["M", "TEFF", "lAl"], "lAl"); r["N3_n"] = int(len(L0))
    B = D[np.isfinite(D.A_LSP) & (D.Ap > 0)]
    r["N4_lAl"] = st.ols(B, "E", ["M", "TEFF", "lAl", "lAp"], "lAl"); r["N4_lAp"] = st.ols(B, "E", ["M", "TEFF", "lAl", "lAp"], "lAp")
    out[k] = r
C = {}
for key in ("N1_inter", "N1_main", "N1_tercile1", "N1_tercile2", "N1_tercile3", "N2_E3", "N2_E1", "N2_diff", "N3", "N4_lAl", "N4_lAp"):
    rs = [out[k][key] for k in out]; c = st.comb(rs); c["per_survey_z"] = [x["coef"] / x["se"] for x in rs]; C[key] = c
v = {"N1_dust_like": bool(C["N1_inter"]["sig"] <= -Z), "N1_photospheric_part": bool(C["N1_tercile1"]["sig"] <= -Z),
     "N2": "excess beyond 3.4um" if C["N2_diff"]["sig"] <= -Z else "not shown",
     "N3": "LSP amplitude carries dust" if C["N3"]["sig"] >= Z else "not detected",
     "N4": "LSP adds beyond pulsation" if C["N4_lAl"]["sig"] >= Z else "not shown"}
res = {"tercile_edges_logA": q.tolist(), "median_logA": med, "per_survey": out, "combined": C, "verdicts": v}
Path(argv[3]).mkdir(parents=True, exist_ok=True); (Path(argv[3]) / "results_n6.json").write_text(json.dumps(res, indent=1, default=float))
for h, c in C.items():
    print("%-12s %+.4f ± %.4f z=%+.2f per-survey z=%s" % (h, c["coef"], c["se"], c["sig"], [round(x, 1) for x in c["per_survey_z"]]))
print(v, "edges", q, {k: out[k]["N3_n"] for k in out})
