"""PREREG1: entry model (E1) and IPW paper estimand (E2) in the GALAH universe.
Usage: python prereg1.py AUDIT_DIR universe.parquet galah_lpv_all.parquet galah_gsrc.parquet OUT.json"""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, sys.argv[1])
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
u = pd.read_parquet(sys.argv[2]); L = pd.read_parquet(sys.argv[3]); S = pd.read_parquet(sys.argv[4])
L = L.drop_duplicates("source_id")
cls = []
for f, a, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
    P, A, _ = split_fourier(f, a); dom, anyp, i = classify(P, A)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    a1 = A[i] if i >= 0 else np.nan
    cls.append((dom, anyp, a1, bool(eq9([a1], [rv1])[0]) if np.isfinite(a1) else False))
L[["lsp_dom", "lsp_any", "a_dom", "ell"]] = pd.DataFrame(cls, index=L.index)
d = u.merge(L[["source_id", "score_lpv", "lsp_dom", "lsp_any", "a_dom", "ell"]], on="source_id", how="left")
d = d.merge(S[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs"]], on="source_id", how="left")
n0 = len(d)
d = d[~d.ell.fillna(False).astype(bool)]                       # catalogue ellipsoidals out of everything (as in the paper / a09)
d = d[np.isfinite(d.phot_g_mean_flux_over_error) & (d.phot_g_n_obs > 0)].copy()
d["E"] = (d.score_lpv >= 3).astype(float); d["Eany"] = d.score_lpv.notna().astype(float)
d["y"] = (d.lsp_dom.fillna(False).astype(bool) & (d.E == 1)).astype(float)
d["lsig"] = np.log10(1.0857 * np.sqrt(d.phot_g_n_obs) / d.phot_g_mean_flux_over_error)
d["Gm"] = d.phot_g_mean_mag - 11.0; d["ln"] = np.log10(d.phot_g_n_obs)
z = (d.lsig - d.lsig.mean()) / d.lsig.std(); d["s1"], d["s2"], d["s3"] = z, z**2, z**3; d["g2"] = d.Gm**2
d["bin"] = lum_bins(d.MKs.to_numpy(float), 0.25, -9.0, None, 15)
ENTRY = ["s1", "s2", "s3", "Gm", "g2", "ln", "FE"]

def fit(dd, covs, y, w=None):
    X, n, _ = design(dd, covs, bins=dd["bin"].to_numpy()); r = fit_logit(X, dd[y].to_numpy(float), n, weights=w)
    return r, X, n

def coef(r, name):
    b, se = r.coef(name); return {"beta": float(b), "se": float(se), "z": float(b / se)}

def e2(dd, ycol="E", floor=0.05):
    r, X, n = fit(dd, ENTRY, ycol)
    p = 1 / (1 + np.exp(-X @ r.beta)); dd = dd.assign(p=p)
    sup = dd[dd.p >= floor]; ent = sup[sup[ycol] == 1]
    r2, _, _ = fit(ent, ["FE"], "y", w=(1 / ent.p).to_numpy())
    return r, float(r2.coef("FE")[0]), len(sup), len(ent), dd

out = {"N universe after ellipsoidal removal and gaia_source match": int(len(d)), "N before": n0,
       "N entrants (score>=3)": int(d.E.sum()), "N LSP-dominant entrants": int(d.y.sum())}
out["B0a P(E|U)"] = coef(fit(d, ["FE"], "E")[0], "FE")
ent = d[d.E == 1]; out["B0b P(y|E) paper estimand"] = coef(fit(ent, ["FE"], "y")[0], "FE")
r1, b_ipw, nsup, nent, dp = e2(d)
out["E1 beta_cond (entry | sigma_G, G, n, M_Ks)"] = coef(r1, "FE")
rng = np.random.default_rng(20261219); boots = {f: [] for f in (0.05, 0.02, 0.10)}; bany = []
pt = {f: e2(d, floor=f)[1] for f in boots}
for k in range(300):
    bb = d.iloc[rng.integers(0, len(d), len(d))].copy()
    for f in boots:
        try: boots[f].append(e2(bb, floor=f)[1])
        except Exception: pass
    if k < 150:
        try: bany.append(e2(bb.assign(E=bb.Eany, y=(bb.lsp_dom.fillna(False).astype(bool) & (bb.Eany == 1)).astype(float)), "E")[1])
        except Exception: pass
for f in boots:
    se = float(np.std(boots[f], ddof=1)); out[f"E2 beta_IPW floor {f}"] = {"beta": pt[f], "se_boot": se, "z": pt[f] / se, "n_boot_ok": len(boots[f])}
out["E2 support"] = {"N giants with p_hat>=0.05": nsup, "entrants in support": nent}
dA = d.assign(E=d.Eany, y=(d.lsp_dom.fillna(False).astype(bool) & (d.Eany == 1)).astype(float))
pa = e2(dA)[1]; sa = float(np.std(bany, ddof=1)); out["E2 variant any-score entry"] = {"beta": pa, "se_boot": sa, "z": pa / sa}
m = out["E2 beta_IPW floor 0.05"]
out["E2 verdict"] = ("survives the entry correction" if m["z"] <= -2 else "explained by catalogue entry" if abs(m["z"]) < 1 else "gray")
dp[["source_id", "E", "y", "FE", "MKs", "lsig", "p"]].to_parquet(sys.argv[5].replace(".json", "_stars.parquet"))
json.dump(out, open(sys.argv[5], "w"), indent=1); print(json.dumps(out, indent=1))
