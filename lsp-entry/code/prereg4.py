"""PREREG4 R4/R5 (catalogue-free variability by luminosity; Teff/colour control).
Usage: python prereg4.py galah_raw.parquet galah_gsrc.parquet xp_all.parquet|none universe.parquet OUT.json"""
import json, sys
import numpy as np, pandas as pd
import statsmodels.api as sm
raw, gs, xpf, uni, outp = sys.argv[1:6]
def prep(d):
    d = d[np.isfinite(d.phot_g_mean_flux_over_error) & (d.phot_g_n_obs > 0) & np.isfinite(d.FE) & np.isfinite(d.MKs)].copy()
    d["lsig"] = np.log10(1.0857 * np.sqrt(d.phot_g_n_obs) / d.phot_g_mean_flux_over_error)
    d["Gm"] = d.phot_g_mean_mag - 11.0; d["ln"] = np.log10(d.phot_g_n_obs); d["g2"] = d.Gm ** 2
    d["bin"] = np.floor(d.MKs / 0.25).astype(int); return d
def ols(d, extra=()):
    X = pd.get_dummies(d["bin"], prefix="b", drop_first=True).astype(float)
    cols = ["FE", "Gm", "g2", "ln"] + list(extra); X[cols] = d[cols].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d.lsig.to_numpy(), X).fit(cov_type="HC1"); b, se = r.params["FE"], r.bse["FE"]
    return {"n": int(len(d)), "slope": float(b), "se": float(se), "z": float(b / se)}
BINS = [("[-3.5,-2.5)", -3.5, -2.5), ("[-4.5,-3.5) MAIN", -4.5, -3.5), ("[-5.5,-4.5)", -5.5, -4.5), ("[-6.5,-5.5)", -6.5, -5.5), ("<-6.5", -20, -6.5)]
def bybin(d):
    return {n: (ols(d[(d.MKs >= lo) & (d.MKs < hi)]) if ((d.MKs >= lo) & (d.MKs < hi)).sum() > 100 else None) for n, lo, hi in BINS}
g = pd.read_parquet(raw)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[g.parallax / g.parallax_error > 5].copy(); g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g["FE"] = g.fe_h
g = prep(g.merge(pd.read_parquet(gs)[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs", "bp_rp"]], on="source_id"))
out = {"GALAH by M_Ks bin": bybin(g)}
lum = g[g.MKs < -4.5]
out["R5 GALAH (+Teff, BP-RP)"] = ols(lum.assign(T=lum.teff / 1000).dropna(subset=["bp_rp"]), extra=("T", "bp_rp"))
if xpf != "none":
    x = prep(pd.read_parquet(xpf))
    out["X by M_Ks bin"] = bybin(x)
    l = x[x.MKs < -4.5]; out["R5 X (+Teff, BP-RP)"] = ols(l.assign(T=l.teff_xgboost / 1000).dropna(subset=["bp_rp"]), extra=("T", "bp_rp"))
m = out["GALAH by M_Ks bin"]["[-4.5,-3.5) MAIN"]
xz = out.get("X by M_Ks bin", {}).get("[-4.5,-3.5) MAIN", {}) or {}
out["R4 verdict"] = ("general (not only LSP giants)" if m["z"] < -2.89 and xz.get("z", 0) < -1.645 else
                     "confined to luminous giants" if abs(m["z"]) < 1 else "gray (or replication pending)")
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
