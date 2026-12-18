"""Audit: LSP definition that does not rest on the Eq. 10 amplitude line (exploratory).
Uses the raw Fourier arrays of the DR4 LPVs with an RV model (anomaly-data/lpv_rv.parquet) joined to the
XP wide sample. Among stars with >= 2 published fundamental periods, 'LSP (ratio)' = the dominant period
is the longer member of a pair with period ratio 4-15 (the LSP / pulsation ratio range).
Usage: python a13_period_ratio.py LPV_RV.parquet STAGE3_STARS KINEMATICS OUT_PREFIX"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.lspclass import as_array, eq10  # noqa: E402
from auditlib.logit import fit_logit, design  # noqa: E402

r = pd.read_parquet(sys.argv[1], columns=["SOURCE_ID", "model_phot_frequency", "model_g_amplitude"])
rows = []
for sid, f, a in zip(r.SOURCE_ID, r.model_phot_frequency, r.model_g_amplitude):
    F, A = as_array(f)[0::2], as_array(a)[0::2]   # layout (f1,2f1,f2,2f2,..) verified on these rows
    m = min(len(F), len(A)); F, A = F[:m], A[:m]
    if m == 0:
        continue
    P = 1 / F; i = int(np.argmax(A)); others = np.delete(P, i)
    ratio = bool(any(4 <= P[i] / po <= 15 for po in others))
    rows.append((sid, m, bool(eq10(P[i], A[i])), ratio))
c = pd.DataFrame(rows, columns=["source_id", "nfund", "eq10_dom", "ratio_dom"])
w = pd.read_parquet(sys.argv[2]); k = pd.read_parquet(sys.argv[3])
w = w.merge(k[["source_id", "radial_velocity"]], on="source_id", how="left").merge(c, on="source_id", how="inner")
w = w[~w.ell.astype(bool) & ~w.bulge.astype(bool) & (w.parallax_over_error > 5) & np.isfinite(w.radial_velocity)].copy()
w["mh"] = w.mh_xgboost.astype(float)
w["M_Ks"] = w.k_m_2mass - 0.078 * w.A0_map.fillna(0) + 5 * np.log10(w.parallax / 100)
w["G"] = w.phot_g_mean_mag - 10; w["lnobs"] = np.log10(w.phot_g_n_obs) - 2.8
w = w[np.isfinite(w[["mh", "M_Ks", "G", "lnobs"]]).all(axis=1) & (w.M_Ks < -3.0)].copy()
out = {}
def b(dd, y):
    lab = np.unique(np.digitize(dd.M_Ks, np.arange(-9.0, -3.0 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, ["mh", "G", "lnobs"], bins=lab)
    rr = fit_logit(X, dd[y].astype(float).to_numpy(), n, maxiter=100, tol=1e-8)
    return {"n": len(dd), "frac": float(dd[y].mean()), "beta": rr.coef("mh")[0], "se": rr.coef("mh")[1]}
out["RV subset, paper definition (all)"] = b(w, "lsp_dom")
m2 = w[w.nfund >= 2]
out[">=2 periods, paper definition"] = b(m2, "lsp_dom")
out[">=2 periods, ratio definition (dominant is long member, ratio 4-15)"] = b(m2, "ratio_dom")
out[">=2 periods, both definitions"] = b(m2.assign(both=m2.ratio_dom & m2.lsp_dom.astype(bool)), "both")
out["agreement paper vs ratio (>=2 periods)"] = float((m2.ratio_dom == m2.lsp_dom.astype(bool)).mean())
json.dump(out, open(f"{sys.argv[4]}_period_ratio.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
