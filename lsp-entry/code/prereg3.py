"""PREREG3: R1 (E1/E2 on sample X), R2 (catalogue-free log sigma_G vs FE), R3 (E1 beta_cond on X).
Usage: python prereg3.py AUDIT_DIR universe.parquet galah_gsrc.parquet xp_raw.parquet xp_lpv.parquet OUT.json  (xp files may be 'none')"""
import json, sys
import numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, sys.argv[1])
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
audit, uni, gsrc, xpraw, xplpv, outp = sys.argv[1:7]

def prep(d):
    d = d[np.isfinite(d.phot_g_mean_flux_over_error) & (d.phot_g_n_obs > 0) & np.isfinite(d.FE) & np.isfinite(d.MKs)].copy()
    d["lsig"] = np.log10(1.0857 * np.sqrt(d.phot_g_n_obs) / d.phot_g_mean_flux_over_error)
    d["Gm"] = d.phot_g_mean_mag - 11.0; d["ln"] = np.log10(d.phot_g_n_obs); d["g2"] = d.Gm ** 2
    z = (d.lsig - d.lsig.mean()) / d.lsig.std(); d["s1"], d["s2"], d["s3"] = z, z ** 2, z ** 3
    d["bin"] = lum_bins(d.MKs.to_numpy(float), 0.25, -9.0, None, 15); return d

def r2(d):
    X = pd.get_dummies(d["bin"].astype(int), prefix="b", drop_first=True).astype(float)
    X[["FE", "Gm", "g2", "ln"]] = d[["FE", "Gm", "g2", "ln"]].to_numpy(); X = sm.add_constant(X)
    r = sm.OLS(d.lsig.to_numpy(), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    return {"n": int(len(d)), "slope dex/dex": float(b), "se": float(se), "z": float(b / se)}

ENTRY = ["s1", "s2", "s3", "Gm", "g2", "ln", "FE"]
def fit(dd, covs, y, w=None):
    X, n, _ = design(dd, covs, bins=dd["bin"].to_numpy()); return fit_logit(X, dd[y].to_numpy(float), n, weights=w), X
def coef(r):
    b, se = r.coef("FE"); return {"beta": float(b), "se": float(se), "z": float(b / se)}
def e2(dd, floor=0.05):
    r, X = fit(dd, ENTRY, "E"); p = 1 / (1 + np.exp(-X @ r.beta)); dd = dd.assign(p=p)
    ent = dd[(dd.p >= floor) & (dd.E == 1)]
    r2_, _ = fit(ent, ["FE"], "y", w=(1 / ent.p).to_numpy()); return r, float(r2_.coef("FE")[0])

out = {}
# R2 discovery: GALAH universe (catalogue ellipsoidals NOT removed here: no catalogue is used at all in R2)
u = pd.read_parquet(uni).merge(pd.read_parquet(gsrc)[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs"]], on="source_id")
out["R2 GALAH (discovery)"] = r2(prep(u))
if xpraw != "none":
    x = pd.read_parquet(xpraw)
    x["MKs"] = x.ks_m + 5 * np.log10(x.parallax / 100); x["FE"] = x.mh_xgboost
    ra, dec = np.radians(x.ra), np.radians(x.dec)
    def sep(r0, d0):
        r0, d0 = np.radians(r0), np.radians(d0)
        return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
    n_raw = len(x)
    x = x[~((sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)) & ~x.source_id.isin(u.source_id) & (x.MKs < -4.5)]
    x = x.sort_values("random_index").head(300000)
    out["X counts"] = {"raw": n_raw, "after MC/GALAH removal and cap": int(len(x))}
    x = prep(x)
    out["R2 X (replication)"] = r2(x)
    if xplpv != "none":
        L = pd.read_parquet(xplpv).drop_duplicates("source_id"); cls = []
        for f, a, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
            P, A, _ = split_fourier(f, a); dom, anyp, i = classify(P, A)
            rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
            a1 = A[i] if i >= 0 else np.nan; cls.append((dom, bool(eq9([a1], [rv1])[0]) if np.isfinite(a1) else False))
        L[["lsp_dom", "ell"]] = pd.DataFrame(cls, index=L.index)
        x = x.merge(L[["source_id", "score_lpv", "lsp_dom", "ell"]], on="source_id", how="left")
        x = x[~x.ell.fillna(False).astype(bool)].copy()
        x["E"] = (x.score_lpv >= 3).astype(float); x["y"] = (x.lsp_dom.fillna(False).astype(bool) & (x.E == 1)).astype(float)
        out["X N entrants, N LSP"] = [int(x.E.sum()), int(x.y.sum())]
        out["R1 B0a P(E|X)"] = coef(fit(x, ["FE"], "E")[0]); out["R1 B0b P(y|E) X"] = coef(fit(x[x.E == 1], ["FE"], "y")[0])
        r1, bi = e2(x); out["R3 = E1 beta_cond on X"] = coef(r1)
        rng = np.random.default_rng(3); bs = []
        for k in range(100):
            try: bs.append(e2(x.iloc[rng.integers(0, len(x), len(x))])[1])
            except Exception: pass
        se = float(np.std(bs, ddof=1)); out["R1 beta_IPW X"] = {"beta": bi, "se_boot": se, "z": bi / se, "n_boot": len(bs)}
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
