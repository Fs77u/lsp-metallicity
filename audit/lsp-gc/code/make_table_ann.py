"""Table 1 analogue with Gaia DR4 GSP-Spec ANN metallicities (lsp-gc). Writes results/table1_ann.{json,md,csv}.
Samples and duplicate rule as v4 Table 1: APOGEE DR17 (base_cuts, DR4 score>=3), GALAH DR4 (h03, 1,399), DR19 new stars
(no flags, 3,112; and with flag_bad/fe_h_flags applied); APOGEE-GALAH and GALAH-DR19 duplicates counted once, in GALAH.
beta = t_common.beta (logit of LSP dominance on metallicity, fixed M_Ks 0.25-mag bins). Combination: inverse-variance (fixed)
and DerSimonian-Laird random effects over APOGEE, GALAH, DR19 no-flag."""
import json, sys
import numpy as np, pandas as pd
import common as c
sys.path.insert(0, str(c.REPO / "audit" / "referee5")); sys.path.insert(0, str(c.REPO / "audit"))
from t_common import beta, ivw  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]
Bf = c.bands()[["source_id", "Ap"]]
G = pd.read_parquet(c.TH / "h03_sample.parquet").merge(Bf, on="source_id", how="left"); G["T"] = G.teff
N = pd.read_parquet(c.TH / "dr19_new_noflag_with_aspcap.parquet"); N["source_id"] = N.sid; N = N[~N.source_id.isin(G.source_id)].merge(Bf, on="source_id", how="left"); N["T"] = N.TEFF
Nf = N[~(N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0))]
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)], columns=["Ap", "a", "b", "cc", "P"])
B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
s = s.merge(B[["source_id", "Ap", "score_dr4"]], on="source_id", how="left"); s = s[s.score_dr4 >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"}); A["T"] = A.TEFF; A = A[~A.source_id.isin(G.source_id)]


def row(name, D, label):
    D = D.merge(ann, on="source_id", how="left"); D = D[np.isfinite(D.FE) & np.isfinite(D.mh_gspspec_ann) & np.isfinite(D.MKs)].copy()
    Da = D.assign(FE=D.mh_gspspec_ann); P = Da[Da.Ap > 0].assign(lap=lambda x: np.log10(x.Ap))
    return {"sample": name, "N": int(len(D)), "N_LSP": int(D.y.sum()), "beta_survey_same_stars": beta(D), "beta_ANN": beta(Da),
            "beta_ANN_plus_logApuls": beta(P, covs=("FE", "lap")), "beta_ANN_Teff>3500": beta(Da[Da["T"] > 3500]), "status": label}


rows = [row("APOGEE DR17 (GALAH duplicates removed)", A, "beta_ANN: pre-registered in lsp-gc PREREG23 (combined SURVIVES rule; written after ANN ΔZ results were known); other columns exploratory"),
        row("GALAH DR4", G, "as above"),
        row("DR19 new, no flags (GALAH duplicates removed)", N, "as above"),
        row("DR19 new, flag_bad and fe_h_flags applied", Nf, "exploratory (not in the combination, as in v4)")]


def dl(rs):
    b = np.array([r["beta"] for r in rs]); v = np.array([r["se"] ** 2 for r in rs]); w = 1 / v
    fe = (w * b).sum() / w.sum(); Q = (w * (b - fe) ** 2).sum(); k = len(b)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())); ws = 1 / (v + tau2); re = (ws * b).sum() / ws.sum()
    return {"fixed": [float(fe), float(w.sum() ** -0.5)], "random_DL": [float(re), float(ws.sum() ** -0.5)], "Q": float(Q), "k": k, "tau2": float(tau2),
            "I2": float(max(0.0, (Q - (k - 1)) / Q)) if Q > 0 else 0.0}


comb = {}
for col in ("beta_survey_same_stars", "beta_ANN", "beta_ANN_plus_logApuls", "beta_ANN_Teff>3500"):
    comb[col] = dl([r[col] for r in rows[:3]])
comb["N"] = int(sum(r["N"] for r in rows[:3]))
out = {"rows": rows, "combined (APOGEE, GALAH, DR19 no-flag; duplicates once, in GALAH)": comb}
R = c.D.parent / "results"
json.dump(out, open(R / "table1_ann.json", "w"), indent=1, default=float)
f = lambda r: f"{r['beta']:+.2f} ± {r['se']:.2f}"  # noqa: E731
lines = ["| Sample | N (LSP) | β survey [Fe/H] (same stars) | β ANN | β ANN + log A_puls | β ANN, Teff > 3500 K | status |", "|---|---|---|---|---|---|---|"]
for r in rows:
    lines.append(f"| {r['sample']} | {r['N']} ({r['N_LSP']}) | {f(r['beta_survey_same_stars'])} | {f(r['beta_ANN'])} | {f(r['beta_ANN_plus_logApuls'])} (N={r['beta_ANN_plus_logApuls']['n']}) | {f(r['beta_ANN_Teff>3500'])} (N={r['beta_ANN_Teff>3500']['n']}) | {r['status']} |")
for kind in ("fixed", "random_DL"):
    vals = [comb[c_][kind] for c_ in ("beta_survey_same_stars", "beta_ANN", "beta_ANN_plus_logApuls", "beta_ANN_Teff>3500")]
    lines.append(f"| Combined, {'inverse-variance' if kind == 'fixed' else 'random effects (DerSimonian–Laird)'} | {comb['N']} | " + " | ".join(f"{v[0]:+.2f} ± {v[1]:.2f}" for v in vals) + " | |")
lines.append("| Heterogeneity (Q, I²) | | " + " | ".join(f"Q={comb[c_]['Q']:.1f}, I²={comb[c_]['I2']:.2f}" for c_ in ("beta_survey_same_stars", "beta_ANN", "beta_ANN_plus_logApuls", "beta_ANN_Teff>3500")) + " | |")
(R / "table1_ann.md").write_text("\n".join(lines) + "\n")
pd.DataFrame([{"sample": r["sample"], "N": r["N"], "N_LSP": r["N_LSP"], **{f"{k}_beta": r[k]["beta"] for k in ("beta_survey_same_stars", "beta_ANN", "beta_ANN_plus_logApuls", "beta_ANN_Teff>3500")},
               **{f"{k}_se": r[k]["se"] for k in ("beta_survey_same_stars", "beta_ANN", "beta_ANN_plus_logApuls", "beta_ANN_Teff>3500")}, "status": r["status"]} for r in rows]).to_csv(R / "table1_ann.csv", index=False)
print("\n".join(lines))
