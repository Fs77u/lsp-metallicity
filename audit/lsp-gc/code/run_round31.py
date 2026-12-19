"""Round 31 (PREREG31.md): paper's beta with flag-clean ANN metallicities (round-23 machinery)."""
import json, sys
import numpy as np, pandas as pd
import common as c
sys.path.insert(0, str(c.REPO / "audit" / "referee5")); sys.path.insert(0, str(c.REPO / "audit"))
from t_common import beta, ivw  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann", "flags_gspspec_ann"]]
fl = ann.flags_gspspec_ann.astype(str); ann["F1"] = ~fl.str.contains("[23]"); ann["F2"] = fl.str[:7].str.fullmatch("[09]{7}")
CUT = sys.argv[1] if len(sys.argv) > 1 else "F1"
G = pd.read_parquet(c.TH / "h03_sample.parquet")
N = pd.read_parquet(c.TH / "dr19_new_noflag_with_aspcap.parquet"); N["source_id"] = N.sid; N = N[~N.source_id.isin(G.source_id)]
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)], columns=["Ap", "a", "b", "cc", "P"])
B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
s = s.merge(B[["source_id", "Ap", "score_dr4"]], on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"}); A = A[~A.source_id.isin(G.source_id)]
out = {}
for k, D in [("GALAH", G), ("DR19", N), ("APOGEE", A)]:
    D = D.merge(ann, on="source_id", how="left"); D = D[np.isfinite(D.FE) & np.isfinite(D.mh_gspspec_ann) & np.isfinite(D.MKs) & (D[CUT] == True)].copy()
    lab = np.unique(np.digitize(D.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]; Dm = pd.get_dummies(lab).to_numpy(float)
    rr = lambda v: v - Dm @ np.linalg.lstsq(Dm, v, rcond=None)[0]  # noqa: E731
    fe, an = rr(D.FE.to_numpy(float)), rr(D.mh_gspspec_ann.to_numpy(float)); lam = float(np.mean(fe * an) / np.var(an))
    b0, b1 = beta(D), beta(D.assign(FE=D.mh_gspspec_ann))
    out[k] = {"n": int(len(D)), "beta_survey": b0, "beta_ANN": b1, "lambda": lam, "beta_ANN_dilution_corrected": float(b1["beta"] / lam) if lam > 0.1 else None,
              "r(FE,ANN)": float(np.corrcoef(fe, an)[0, 1])}
    if k == "APOGEE":
        P = D[D.Ap > 0].assign(lap=lambda x: np.log10(x.Ap))
        out[k]["beta_survey + logA"] = beta(P, covs=("FE", "lap")); out[k]["beta_ANN + logA"] = beta(P.assign(FE=P.mh_gspspec_ann), covs=("FE", "lap"))
out["combined"] = {"survey": ivw([out[k]["beta_survey"] for k in ("GALAH", "DR19", "APOGEE")]), "ANN": ivw([out[k]["beta_ANN"] for k in ("GALAH", "DR19", "APOGEE")])}
cb = out["combined"]["ANN"]; out["verdict"] = "SURVIVES" if cb["beta"] / cb["se"] <= -3 else ("FAILS" if abs(cb["beta"]) < 2 * cb["se"] else "grey")
json.dump(out, open(f"/mnt/project-files/lsp-gc/results/round31_results_{CUT}.json", "w"), indent=1, default=float)
for k in ("GALAH", "DR19", "APOGEE"):
    r = out[k]; print(k, r["n"], "survey %.2f±%.2f ANN %.2f±%.2f lam %.2f corr %s r %.2f" % (r["beta_survey"]["beta"], r["beta_survey"]["se"], r["beta_ANN"]["beta"], r["beta_ANN"]["se"], r["lambda"], r["beta_ANN_dilution_corrected"], r["r(FE,ANN)"]))
print("APOGEE +logA", {k: (round(out["APOGEE"][k]["beta"], 2), round(out["APOGEE"][k]["se"], 2)) for k in ("beta_survey + logA", "beta_ANN + logA")})
print("combined", {k: (round(v["beta"], 3), round(v["se"], 3)) for k, v in out["combined"].items()}, out["verdict"])
