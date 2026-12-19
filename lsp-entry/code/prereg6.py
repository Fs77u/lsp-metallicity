"""PREREG6 R9/R10: faint giants, log sigma_G on [Fe/H] at fixed logg, Teff (+BP-RP).
Usage: python prereg6.py galah_raw.parquet galah_gsrc.parquet xp_all.parquet|none OUT.json"""
import json, sys
import numpy as np, pandas as pd, statsmodels.api as sm
raw, gs, xpf, outp = sys.argv[1:5]
def ols(d, extra):
    d = d.dropna(subset=list(extra) + ["FE", "lsig"])
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float)
    cols = ["FE", "Gm", "g2", "ln"] + list(extra); X[cols] = d[cols].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d.lsig.to_numpy(), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    return {"n": int(len(d)), "slope": float(b), "se": float(se), "z": float(b / se)}
def prep(d):
    d = d[np.isfinite(d.phot_g_mean_flux_over_error) & (d.phot_g_n_obs > 0)].copy()
    d["lsig"] = np.log10(1.0857 * np.sqrt(d.phot_g_n_obs) / d.phot_g_mean_flux_over_error)
    d["Gm"] = d.phot_g_mean_mag - 11.0; d["ln"] = np.log10(d.phot_g_n_obs); d["g2"] = d.Gm ** 2; return d
g = pd.read_parquet(raw)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[(g.parallax / g.parallax_error > 5) & (g.MKs >= -3.5) & (g.MKs < -2.5)].copy()
g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h; g["T"] = g.teff / 1000; g["LG"] = g.logg
g = prep(g.merge(pd.read_parquet(gs)[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs", "bp_rp"]], on="source_id"))
out = {"R9 GALAH": ols(g, ("LG", "T")), "R10 GALAH": ols(g, ("LG", "T", "bp_rp")),
       "median sigma_G mag": float(10 ** g.lsig.median())}
if xpf != "none":
    x = prep(pd.read_parquet(xpf)); x = x[(x.MKs >= -3.5) & (x.MKs < -2.5)].copy()
    x["T"] = x.teff_xgboost / 1000; x["LG"] = x.logg_xgboost
    out["R9 X"] = ols(x, ("LG", "T")); out["R10 X"] = ols(x, ("LG", "T", "bp_rp"))
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
