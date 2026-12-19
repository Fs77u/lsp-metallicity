"""Audit: (1) check the assumed layout of model_phot_frequency on real DR4 rows; (2) re-classify LSP
independently from the raw Fourier arrays; (3) ellipsoidal-removal completeness: Eq. 9 needs an RV model,
which only bright stars have, so ellipsoidals survive more often among faint (=distant, more metal-poor)
stars. Restrict to stars WITH an RV model, where ellipsoidals are removable, and refit beta.
Input: anomaly-data/lpv_rv.parquet (104,816 DR4 LPVs with an RV model; raw DR4 rows saved by the project).
Usage: python a12_rv_subset.py LPV_RV.parquet APOGEE_TABLE STAGE3_STARS KINEMATICS OUT_PREFIX
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.lspclass import split_fourier, classify, eq9, as_array  # noqa: E402
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

r = pd.read_parquet(sys.argv[1], columns=["SOURCE_ID", "score_lpv", "model_phot_frequency", "model_g_amplitude",
                                            "model_rv_amplitude", "model_phot_num_frequencies"])
res = []
for f, a, rv in zip(r.model_phot_frequency, r.model_g_amplitude, r.model_rv_amplitude):
    P, A, ok = split_fourier(f, a)
    dom, anyp, i = classify(P, A)
    rva = as_array(rv); rv1 = rva[0] if len(rva) else np.nan
    res.append((dom, anyp, ok, P[i] if i >= 0 else np.nan, A[i] if i >= 0 else np.nan, rv1, len(P)))
r[["lsp_dom_a", "lsp_any_a", "order_ok", "p_dom_a", "a_dom_a", "a_rv1", "nfund"]] = pd.DataFrame(res, index=r.index)
r["ell_a"] = eq9(r.a_dom_a, r.a_rv1)
out = {"n_rows": len(r), "frac_order_as_assumed": float(r.order_ok.mean()),
       "n_order_violations": int((~r.order_ok).sum()),
       "num_frequencies_counts": r.model_phot_num_frequencies.value_counts().to_dict()}
bad = r[~r.order_ok].head(5)
out["examples_order_violation"] = [{"source_id": int(s), "freq": list(np.round(as_array(f), 6))}
                                   for s, f in zip(bad.SOURCE_ID, bad.model_phot_frequency)]
# compare with project flags (APOGEE table)
s = pd.read_parquet(sys.argv[2])
m = s.merge(r[["SOURCE_ID", "lsp_dom_a", "lsp_any_a", "ell_a"]], left_on="source_id", right_on="SOURCE_ID", how="left")
both = m[m.lsp_dom_a.notna()]
out["apogee_overlap"] = len(both)
out["agree_lsp_dom"] = float((both.lsp_dom.astype(bool) == both.lsp_dom_a.astype(bool)).mean())
out["agree_ell"] = float((both.ell.astype(bool) == both.ell_a.astype(bool)).mean())
# beta with / without RV model (ellipsoidal removal possible only with RV model)
m["has_rv"] = m.lsp_dom_a.notna()
d = base_cuts(m)
E = np.arange(-9.0, -4.5 + 1e-9, 0.25)
def beta(dd, col="FE_H", y="y"):
    lab = np.unique(np.digitize(dd.MKs, E), return_inverse=True)[1]
    X, n, _ = design(dd, [col], bins=lab)
    return fit_logit(X, dd[y].to_numpy(float), n).coef(col)
out["apogee_all"] = beta(d)
out["apogee_with_rv_model"] = beta(d[d.has_rv]); out["n_with_rv"] = int(d.has_rv.sum())
out["apogee_without_rv_model"] = beta(d[~d.has_rv])
out["apogee_with_rv_model_audit_class"] = beta(d[d.has_rv].assign(ya=lambda x: x.lsp_dom_a.astype(float)), y="ya")
out["frac_with_rv_model_FeH<-0.7_vs_>=-0.7"] = [float(d[d.FE_H < -0.7].has_rv.mean()), float(d[d.FE_H >= -0.7].has_rv.mean())]
# XP wide sample
w = pd.read_parquet(sys.argv[3]); k = pd.read_parquet(sys.argv[4])
w = w.merge(k[["source_id", "radial_velocity"]], on="source_id", how="left")
w = w[~w.ell.astype(bool) & ~w.bulge.astype(bool) & (w.parallax_over_error > 5) & np.isfinite(w.radial_velocity)].copy()
w["mh"] = w.mh_xgboost.astype(float)
w["M_Ks"] = w.k_m_2mass - 0.078 * w.A0_map.fillna(0) + 5 * np.log10(w.parallax / 100)
w["G"] = w.phot_g_mean_mag - 10; w["lnobs"] = np.log10(w.phot_g_n_obs) - 2.8
w = w[np.isfinite(w[["mh", "M_Ks", "G", "lnobs"]]).all(axis=1) & (w.M_Ks < -3.0)].copy()
w["has_rv"] = w.source_id.isin(r.SOURCE_ID)
labw = lambda x: np.unique(np.digitize(x.M_Ks, np.arange(-9.0, -3.0 + 1e-9, 0.25)), return_inverse=True)[1]
for nm, ww in [("xp_all", w), ("xp_with_rv_model", w[w.has_rv]), ("xp_without_rv_model", w[~w.has_rv])]:
    X, n, _ = design(ww, ["mh", "G", "lnobs"], bins=labw(ww))
    out[nm] = fit_logit(X, ww.lsp_dom.astype(float).to_numpy(), n, maxiter=100, tol=1e-8).coef("mh") + (len(ww),)
json.dump(out, open(f"{sys.argv[5]}_rvsubset.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
