"""PREREG9 R16/R17: fast vs slow Gaia G variability of faint single giants. Usage: python prereg9.py EPOCHDIR galah_raw galah_gsrc galah_bin galah_mass OUT.json"""
import glob, json, sys
import numpy as np, pandas as pd, statsmodels.api as sm
ed, raw, gs, bn, ms, outp = sys.argv[1:7]
E = pd.concat([pd.read_parquet(f) for f in glob.glob(f"{ed}/b*.parquet")])
rows = []
for sid, d in E.groupby("source_id"):
    d = d[np.isfinite(d.g_mag) & (d.g_flux_over_error > 20)].sort_values("g_obs_time")
    if len(d) < 30: continue
    t, m, e = d.g_obs_time.to_numpy(), d.g_mag.to_numpy(), 1.0857 / d.g_flux_over_error.to_numpy()
    dt = np.diff(t); k = dt < 0.5
    if k.sum() < 10: continue
    dm = np.diff(m)[k] / np.sqrt(2); ne = np.median(np.sqrt(e[1:][k] ** 2 + e[:-1][k] ** 2) / np.sqrt(2))
    s = 1.4826 * np.median(np.abs(dm - np.median(dm))); fast = np.sqrt(max(s ** 2 - ne ** 2, ne ** 2 * 0.01)); flag = s <= ne
    rm = pd.Series(m, index=pd.to_datetime(t, unit="D")).rolling("30D", center=True).median().to_numpy()
    r = m - rm; slow = 1.4826 * np.median(np.abs(r - np.median(r)))
    rows.append((int(sid), fast, slow, bool(flag), int(k.sum()), ne))
V = pd.DataFrame(rows, columns=["source_id", "sfast", "sslow", "noiseflag", "npair", "noise"])
g = pd.read_parquet(raw)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h; g["T"] = g.teff / 1000; g["LG"] = g.logg
g = g.merge(V, on="source_id").merge(pd.read_parquet(gs)[["source_id", "phot_g_mean_mag", "phot_g_n_obs"]], on="source_id")
g = g.merge(pd.read_parquet(ms).drop_duplicates("sobject_id"), on="sobject_id", how="left")
g["LM"] = np.log10(g.mass); g["Gm"] = g.phot_g_mean_mag - 11; g["g2"] = g.Gm ** 2; g["ln"] = np.log10(g.phot_g_n_obs)
def ols(d, ycol):
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=["FE", "LG", "T", "LM", ycol])
    X = pd.get_dummies(np.floor(d.MKs / 0.25).astype(int), prefix="b", drop_first=True).astype(float)
    cols = ["FE", "Gm", "g2", "ln", "LG", "T", "LM"]; X[cols] = d[cols].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(np.log10(d[ycol].to_numpy()), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    return {"n": int(len(d)), "slope": float(b), "se": float(se), "z": float(b / se), "median (mag)": float(d[ycol].median()),
            "coef LG": float(r.params["LG"])}
def rule(o, w):
    return (f"{w} variability contradicts Kepler" if o["z"] < -3.06 else f"{w} variability agrees with Kepler" if o["z"] > 3.06 else "unclear")
out = {"stars analysed": int(len(g)), "fraction at noise level (fast)": float(g.noiseflag.mean()), "median noise per epoch": float(g.noise.median())}
out["R16 fast"] = ols(g, "sfast"); out["R16 verdict"] = rule(out["R16 fast"], "fast (granulation-like)")
out["R17 slow"] = ols(g, "sslow"); out["R17 verdict"] = rule(out["R17 slow"], "slow")
out["(descr) R16 excluding noise-level stars"] = ols(g[~g.noiseflag], "sfast")
g.to_parquet(outp.replace(".json", "_stars.parquet")); json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
