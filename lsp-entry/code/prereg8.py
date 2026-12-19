"""PREREG8 R14 (GALAH, + log mass) and R15 (X with FLAME mass). Usage: python prereg8.py galah_raw galah_gsrc galah_bin galah_mass xp_all|none xp_flame|none OUT.json"""
import json, sys
import numpy as np, pandas as pd, statsmodels.api as sm
raw, gs, bn, ms, xpf, xfl, outp = sys.argv[1:8]
def ols(d, extra):
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=list(extra) + ["FE", "lsig"])
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float)
    cols = ["FE", "Gm", "g2", "ln"] + list(extra); X[cols] = d[cols].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d.lsig.to_numpy(), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    o = {"n": int(len(d)), "slope": float(b), "se": float(se), "z": float(b / se)}
    for c in extra: o[f"coef {c}"] = [float(r.params[c]), float(r.bse[c])]
    return o
def prep(d):
    d = d[np.isfinite(d.phot_g_mean_flux_over_error) & (d.phot_g_n_obs > 0)].copy()
    d["lsig"] = np.log10(1.0857 * np.sqrt(d.phot_g_n_obs) / d.phot_g_mean_flux_over_error)
    d["Gm"] = d.phot_g_mean_mag - 11; d["g2"] = d.Gm ** 2; d["ln"] = np.log10(d.phot_g_n_obs); return d
g = pd.read_parquet(raw)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[(g.parallax / g.parallax_error > 5) & (g.MKs >= -3.5) & (g.MKs < -2.5)].copy()
g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h; g["T"] = g.teff / 1000; g["LG"] = g.logg
g = g.merge(pd.read_parquet(gs)[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs"]], on="source_id")
g = g.merge(pd.read_parquet(bn), on="source_id", suffixes=("_galah", "")).merge(pd.read_parquet(ms).drop_duplicates("sobject_id"), on="sobject_id", how="left")
g = prep(g); g["single"] = (g.ruwe < 1.2) & (g.rv_nb_transits >= 10) & (g.rv_renormalised_gof < 4)
with np.errstate(invalid="ignore", divide="ignore"):
    g["LM"] = np.log10(g.mass); g["LA"] = np.log10(g.age)
s = g[g.single]
out = {"R14 faint single + log mass": ols(s, ("LG", "T", "LM")), "R11 same stars without mass": ols(s.dropna(subset=["LM"]), ("LG", "T")),
       "(descr) + log age": ols(s, ("LG", "T", "LA")), "(descr) all faint + log mass": ols(g, ("LG", "T", "LM")),
       "corr(FE, log mass) single": float(s[["FE", "LM"]].corr().iloc[0, 1])}
o = out["R14 faint single + log mass"]
out["R14 verdict"] = ("Gaia contradicts the Kepler granulation-metallicity scaling at fixed mass, log g, Teff" if o["z"] < -3.03 else
                      "consistent with Kepler: mass effect" if o["z"] > 3.03 else "unclear")
if xpf != "none" and xfl != "none":
    x = prep(pd.read_parquet(xpf) if xfl == "same" else pd.read_parquet(xpf).merge(pd.read_parquet(xfl), on="source_id"))
    x = x[(x.MKs >= -3.5) & (x.MKs < -2.5) & (x.ruwe < 1.2)].copy()
    x["T"] = x.teff_xgboost / 1000; x["LG"] = x.logg_xgboost
    with np.errstate(invalid="ignore", divide="ignore"): x["LM"] = np.log10(x.mass_flame)
    if "rv_renormalised_gof" in x: x = x[~((x.rv_nb_transits >= 10) & (x.rv_renormalised_gof > 4))]
    out["R15 X + log FLAME mass"] = ols(x, ("LG", "T", "LM")); out["(descr) X without mass"] = ols(x.dropna(subset=["LM"]), ("LG", "T"))
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
