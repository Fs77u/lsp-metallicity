"""Figure for REPORT_ja: binned residual variability vs [Fe/H] for faint single giants (GALAH) and dwarfs.
Mean residuals of log10 sigma_G after the controls (giants: M_Ks bins, G, G^2, log n, log g, Teff, log mass; dwarfs: M_G bins, G, G^2, log n).
Usage: python make_fig.py prereg8_stars? (rebuilds from data) OUT.png"""
import sys
import numpy as np, pandas as pd, statsmodels.api as sm
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/ipafont-gothic/ipag.ttf"); plt.rcParams["font.family"] = "IPAGothic"
D = "/mnt/project-files/lsp-entry/data/"
def resid(d, bins, extra, col="lsig"):
    # Frisch-Waugh: both log sigma_G and [Fe/H] are residualised on the controls, so the binned trend equals the regression slope
    X = pd.get_dummies(bins, prefix="b", drop_first=True).astype(float); X[extra] = d[extra].to_numpy(float); X = sm.add_constant(X)
    r = sm.OLS(d[col].to_numpy(), X).fit(); return d[col].to_numpy() - r.fittedvalues.to_numpy()
g = pd.read_parquet(D + "galah_raw.parquet")
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[(g.parallax / g.parallax_error > 5) & (g.MKs >= -3.5) & (g.MKs < -2.5)].copy(); g["source_id"] = g.gaiadr3_source_id.astype(np.int64)
g = g.merge(pd.read_parquet(D + "galah_gsrc.parquet")[["source_id", "phot_g_mean_mag", "phot_g_mean_flux_over_error", "phot_g_n_obs"]], on="source_id")
g = g.merge(pd.read_parquet(D + "galah_bin.parquet"), on="source_id", suffixes=("_galah", "")).merge(pd.read_parquet(D + "galah_mass.parquet").drop_duplicates("sobject_id"), on="sobject_id")
g = g[(g.ruwe < 1.2) & (g.rv_nb_transits >= 10) & (g.rv_renormalised_gof < 4) & (g.mass > 0)].copy()
for d in [g]:
    d["lsig"] = np.log10(1.0857 * np.sqrt(d.phot_g_n_obs) / d.phot_g_mean_flux_over_error); d["Gm"] = d.phot_g_mean_mag - 11; d["g2"] = d.Gm ** 2; d["ln"] = np.log10(d.phot_g_n_obs)
g["T"] = g.teff / 1000; g["LM"] = np.log10(g.mass); g = g.dropna(subset=["lsig", "fe_h", "logg", "T", "LM"])
bg = np.floor(g.MKs / 0.25).astype(int); cg = ["Gm", "g2", "ln", "logg", "T", "LM"]
g["r"] = resid(g, bg, cg); g["fx"] = resid(g, bg, cg, "fe_h") + g.fe_h.mean()
w = pd.read_parquet(D + "dwarfs.parquet"); w = w[np.isfinite(w.phot_g_mean_flux_over_error) & (w.phot_g_n_obs > 0) & w.phot_g_mean_mag.between(8, 14)].copy()
w["lsig"] = np.log10(1.0857 * np.sqrt(w.phot_g_n_obs) / w.phot_g_mean_flux_over_error); w["Gm"] = w.phot_g_mean_mag - 11; w["g2"] = w.Gm ** 2; w["ln"] = np.log10(w.phot_g_n_obs)
w = w.dropna(subset=["lsig", "fe_h"]); bw = np.floor((w.phot_g_mean_mag + 5 * np.log10(w.parallax / 100)) / 0.25).astype(int)
w["r"] = resid(w, bw, ["Gm", "g2", "ln"]); w["fx"] = resid(w, bw, ["Gm", "g2", "ln"], "fe_h") + w.fe_h.mean()
fig, ax = plt.subplots(figsize=(6.4, 4.2))
for d, lab, c in [(g, "巨星(連星らしい星を除く、重さ・重力・温度をそろえた)", "C3"), (w, "矮星(太陽のような星)", "C0")]:
    e = np.arange(-1.0, 0.45, 0.15); m = []; s = []; x = []
    for lo in e:
        k = (d.fx >= lo) & (d.fx < lo + 0.15)
        if k.sum() > 30: x.append(lo + 0.075); m.append(100 * (10 ** d.r[k].mean() - 1)); s.append(100 * d.r[k].std() / np.sqrt(k.sum()) * np.log(10))
    ax.errorbar(x, m, s, fmt="o-", color=c, label=lab)
ax.axhline(0, color="gray", lw=0.8); ax.set_xlabel("金属量 [Fe/H](ほかの条件をそろえた値、右ほど金属が多い)"); ax.set_ylabel("明るさの揺れの大きさ(平均との差、%)")
ax.legend(fontsize=8); ax.set_title("Gaiaで測った星の明るさの揺れと金属量(GALAH)", fontsize=10); fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150)
print(len(g), len(w))
