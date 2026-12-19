"""PREREG11 S1/S2: slow and fast variability of faint single giants. GALAH (1,500 + new 3,000) and X (3,000).
Usage: python prereg11.py OUT.json"""
import glob, json, sys
import numpy as np, pandas as pd, statsmodels.api as sm
D = "/mnt/project-files/lsp-entry/data/"
def var(ed_list):
    E = pd.concat([pd.read_parquet(f) for ed in ed_list for f in glob.glob(f"{ed}/b*.parquet")]); rows = []
    for sid, d in E.groupby("source_id"):
        d = d[np.isfinite(d.g_mag) & (d.g_flux_over_error > 20)].sort_values("g_obs_time")
        if len(d) < 30: continue
        t, m, e = d.g_obs_time.to_numpy(), d.g_mag.to_numpy(), 1.0857 / d.g_flux_over_error.to_numpy()
        dt = np.diff(t); k = dt < 0.5
        if k.sum() < 10: continue
        dm = np.diff(m)[k] / np.sqrt(2); ne = np.median(np.sqrt(e[1:][k] ** 2 + e[:-1][k] ** 2) / np.sqrt(2))
        s = 1.4826 * np.median(np.abs(dm - np.median(dm))); fast = np.sqrt(max(s ** 2 - ne ** 2, ne ** 2 * 0.01))
        tot = 1.4826 * np.median(np.abs(m - np.median(m))); slow = np.sqrt(max(tot ** 2 - fast ** 2, 0.01 * ne ** 2))
        rows.append((int(sid), fast, slow))
    return pd.DataFrame(rows, columns=["source_id", "sfast", "sslow"])
def ols(d, y):
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=["FE", "LG", "T", "LM", y])
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float)
    c = ["FE", "Gm", "g2", "ln", "LG", "T", "LM"]; X[c] = d[c].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(np.log10(d[y].to_numpy()), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    return {"n": int(len(d)), "slope": float(b), "se": float(se), "z": float(b / se)}
# GALAH
g = pd.read_parquet(D + "galah_raw.parquet")
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h; g["T"] = g.teff / 1000; g["LG"] = g.logg
g = g.merge(pd.read_parquet(D + "galah_gsrc.parquet")[["source_id", "phot_g_mean_mag", "phot_g_n_obs"]], on="source_id")
g = g.merge(pd.read_parquet(D + "galah_mass.parquet").drop_duplicates("sobject_id"), on="sobject_id", how="left")
with np.errstate(invalid="ignore", divide="ignore"): g["LM"] = np.log10(g.mass)
G = g.merge(var([D + "epoch_faint", D + "epoch_p11_galah"]), on="source_id")
x = pd.read_parquet(D + "xp_all.parquet"); x["T"] = x.teff_xgboost / 1000; x["LG"] = x.logg_xgboost
with np.errstate(invalid="ignore", divide="ignore"): x["LM"] = np.log10(x.mass_flame)
Xs = x.merge(var([D + "epoch_p11_x"]), on="source_id")
for d in (G, Xs):
    d["Gm"] = d.phot_g_mean_mag - 11; d["g2"] = d.Gm ** 2; d["ln"] = np.log10(d.phot_g_n_obs)
out = {"S1 slow GALAH": ols(G, "sslow"), "S1 slow X": ols(Xs, "sslow"), "S2 fast GALAH": ols(G, "sfast"), "S2 fast X": ols(Xs, "sfast")}
a, b = out["S1 slow GALAH"], out["S1 slow X"]
out["S1 verdict"] = "discovery criterion met" if a["z"] < -3.12 and b["z"] < -1.645 else "not met"
a, b = out["S2 fast GALAH"], out["S2 fast X"]
out["S2 verdict"] = "fast variability follows Kepler" if a["z"] > 3.12 and b["z"] > 1.645 else "not met"
json.dump(out, open(sys.argv[1], "w"), indent=1); print(json.dumps(out, indent=1))
