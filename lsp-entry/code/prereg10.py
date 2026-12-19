"""PREREG10 R18: same GALAH stars, GALAH [Fe/H] vs XP [M/H]. Usage: python prereg10.py galah_raw galah_gsrc galah_xgb OUT.json"""
import json, sys
import numpy as np, pandas as pd, statsmodels.api as sm
raw, gs, xg, outp = sys.argv[1:5]
g = pd.read_parquet(raw)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[g.parallax / g.parallax_error > 5].copy(); g["source_id"] = g.gaiadr3_source_id.astype(np.int64)
g = g.merge(pd.read_parquet(gs)[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs"]], on="source_id").merge(pd.read_parquet(xg), on="source_id")
g = g[np.isfinite(g.phot_g_mean_flux_over_error) & (g.phot_g_n_obs > 0) & np.isfinite(g.mh_xgboost) & np.isfinite(g.fe_h)].copy()
g["lsig"] = np.log10(1.0857 * np.sqrt(g.phot_g_n_obs) / g.phot_g_mean_flux_over_error); g["Gm"] = g.phot_g_mean_mag - 11; g["g2"] = g.Gm ** 2; g["ln"] = np.log10(g.phot_g_n_obs)
def ols(d, fe, y="lsig", extra=()):
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float)
    c = [fe, "Gm", "g2", "ln"] + list(extra); X[c] = d[c].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d[y].to_numpy(), X).fit(cov_type="HC1"); return {"n": int(len(d)), "slope": float(r.params[fe]), "se": float(r.bse[fe]), "z": float(r.params[fe] / r.bse[fe])}
out = {}
for lab, d in [("luminous M_Ks<-4.5", g[g.MKs < -4.5]), ("faint [-3.5,-2.5)", g[(g.MKs >= -3.5) & (g.MKs < -2.5)])]:
    a, b = ols(d, "fe_h"), ols(d, "mh_xgboost")
    out[lab] = {"GALAH [Fe/H]": a, "XP [M/H]": b, "corr": float(d[["fe_h", "mh_xgboost"]].corr().iloc[0, 1]),
                "verdict": ("sign difference comes from the metallicity scale" if b["z"] > 1.645 and a["z"] < -3.08 else
                            "samples differ, not the scales" if np.sign(a["slope"]) == np.sign(b["slope"]) else "unclear")}
    d = d.assign(dxp=d.mh_xgboost - d.fe_h)
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float); X[["lsig", "Gm", "g2", "ln"]] = d[["lsig", "Gm", "g2", "ln"]].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d.dxp.to_numpy(), X).fit(cov_type="HC1"); out[lab]["(descr) d(XP-GALAH)/d log sigma_G"] = [float(r.params["lsig"]), float(r.bse["lsig"])]
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
