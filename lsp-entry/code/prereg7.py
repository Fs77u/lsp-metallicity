"""PREREG7 R11-R13. Usage: python prereg7.py galah_raw galah_gsrc galah_bin OUT.json"""
import json, sys
import numpy as np, pandas as pd, statsmodels.api as sm
sys.path.insert(0, "/home/claude/fs77u/lsp-metallicity/audit")
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
raw, gs, bn, outp = sys.argv[1:5]
g = pd.read_parquet(raw)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[g.parallax / g.parallax_error > 5].copy(); g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h
g["T"] = g.teff / 1000; g["LG"] = g.logg
g = g.merge(pd.read_parquet(gs)[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs"]], on="source_id").merge(pd.read_parquet(bn), on="source_id", suffixes=("_galah", ""))
g = g[np.isfinite(g.phot_g_mean_flux_over_error) & (g.phot_g_n_obs > 0)].copy()
g["lsig"] = np.log10(1.0857 * np.sqrt(g.phot_g_n_obs) / g.phot_g_mean_flux_over_error); g["Gm"] = g.phot_g_mean_mag - 11; g["g2"] = g.Gm ** 2; g["ln"] = np.log10(g.phot_g_n_obs)
g["single"] = (g.ruwe < 1.2) & (g.rv_nb_transits >= 10) & (g.rv_renormalised_gof < 4)
g["rvvar"] = ((g.rv_nb_transits >= 10) & (g.rv_renormalised_gof > 4)).astype(float)
def ols(d, extra):
    d = d.dropna(subset=list(extra) + ["FE", "lsig"])
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float)
    cols = ["FE", "Gm", "g2", "ln"] + list(extra); X[cols] = d[cols].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d.lsig.to_numpy(), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    return {"n": int(len(d)), "slope": float(b), "se": float(se), "z": float(b / se)}
def rule(o, ref):
    return ("not explained by close binaries" if o["z"] < -3.0 and abs(o["slope"]) >= 0.5 * ref else
            "explained by close binaries" if abs(o["z"]) < 1 else "gray")
f = g[(g.MKs >= -3.5) & (g.MKs < -2.5)]; L = g[g.MKs < -4.5]
out = {"single fraction faint / luminous": [float(f.single.mean()), float(L.single.mean())]}
out["R11 faint single"] = ols(f[f.single], ("LG", "T")); out["R11 verdict"] = rule(out["R11 faint single"], 0.0755)
fr = f[f.rv_nb_transits >= 10].copy(); fr["bin"] = lum_bins(fr.MKs.to_numpy(float), 0.25, -9.0, None, 15)
X, n, _ = design(fr, ["FE"], bins=fr["bin"].to_numpy()); r = fit_logit(X, fr.rvvar.to_numpy(float), n); b, se = r.coef("FE")
out["R12 logit P(RV-variable) faint"] = {"n": int(len(fr)), "frac": float(fr.rvvar.mean()), "beta": float(b), "se": float(se), "z": float(b / se)}
out["R13 luminous single"] = ols(L[L.single], ()); out["R13 verdict"] = rule(out["R13 luminous single"], 0.109)
out["(descriptive) faint RV-variable only"] = ols(f[f.rvvar == 1], ("LG", "T"))
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
