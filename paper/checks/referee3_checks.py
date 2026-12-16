"""Checks for the external referee report (2026-12-16).
1. Does APOGEE [Fe/H] depend on variability amplitude at fixed luminosity and Teff?
   If variability biased ASPCAP, [Fe/H] would drift with LSP / pulsation amplitude.
2. XP wide sample with an infrared colour (J-Ks)0 as Teff proxy.
Run: python paper/checks/referee3_checks.py APOGEE_PARQUET STAGE3_STARS_PARQUET
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from referee_checks import fit  # noqa: E402
OUT = Path(__file__).resolve().parent
rows = []


def ols(d, y, xs):
    X = np.column_stack([np.ones(len(d))] + [d[x].to_numpy(float) for x in xs])
    b, *_ = np.linalg.lstsq(X, d[y].to_numpy(float), rcond=None)
    r = d[y].to_numpy(float) - X @ b
    C = np.linalg.inv(X.T @ X) * r.var(ddof=X.shape[1])
    return b[1:], np.sqrt(np.diag(C))[1:]


s = pd.read_parquet(sys.argv[1])
q = (~s.mc) & (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
    & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
carbon = ((s.C_FE - s.O_FE) > 0.2).fillna(False)
p = s[q & ~carbon & (s.parallax_over_error > 5) & (s.MKs_plx < -4.5)].copy()
p["logA_lsp"] = np.log10(p.amp_lsp)
p["logA_dom"] = np.log10(p.a_dom)
p["dxp"] = p.mh_xgboost - p.FE_H
for name, d, y, xs in [
    ("LSP stars: [Fe/H] vs log A_LSP | M_K, Teff", p[(p.lsp_dom == 1) & np.isfinite(p.logA_lsp)], "FE_H", ["logA_lsp", "MKs_plx", "TEFF"]),
    ("non-LSP: [Fe/H] vs log A_dom | M_K, Teff", p[(p.lsp_dom == 0) & np.isfinite(p.logA_dom)], "FE_H", ["logA_dom", "MKs_plx", "TEFF"]),
    ("all: [Fe/H] vs log A_dom | M_K, Teff", p[np.isfinite(p.logA_dom)], "FE_H", ["logA_dom", "MKs_plx", "TEFF"]),
    ("LSP stars: XP-APOGEE vs log A_LSP | M_K, Teff", p[(p.lsp_dom == 1) & np.isfinite(p.logA_lsp) & np.isfinite(p.dxp)], "dxp", ["logA_lsp", "MKs_plx", "TEFF"]),
]:
    b, e = ols(d, y, xs)
    rows.append({"test": name, "n": len(d), "slope": b[0], "se": e[0]})
    print(f"{name:50s} n={len(d):5d} d{y}/d{xs[0]} = {b[0]:+.4f}±{e[0]:.4f}")
# implied bias if LSP stars had the median LSP amplitude vs zero: slope * (median logA - min) is not defined;
# report the shift between 25th and 75th percentile of A_LSP
lsp = p[(p.lsp_dom == 1) & np.isfinite(p.logA_lsp)]
iqr = lsp.logA_lsp.quantile(0.75) - lsp.logA_lsp.quantile(0.25)
print("IQR of log A_LSP:", round(iqr, 3))
# Logistic with J-K and Teff
p["JK0"] = p.JK
for name, covs in [("APOGEE + J-K", ["FE_H", "JK0"]), ("APOGEE + Teff", ["FE_H", "TEFF"]), ("APOGEE + Teff + J-K", ["FE_H", "TEFF", "JK0"])]:
    dd, r = fit(p, covs, "lsp_dom", "MKs_plx", -9.0, -4.5, 0.25)
    rows.append({"test": name, "n": len(dd), "slope": r["FE_H"][0], "se": r["FE_H"][1]})
    print(f"{name:50s} n={len(dd)} " + " ".join(f"{c}={v:+.3f}±{e:.3f}" for c, (v, e) in r.items()))
# XP wide with colour
w = pd.read_parquet(sys.argv[2])
w = w[(~w.mc) & (~w.bulge.astype(bool)) & (~w.ell.astype(bool)) & (w.parallax_over_error > 5)
      & np.isfinite(w.k_m_2mass) & np.isfinite(w.j_m_2mass) & np.isfinite(w.mh_xgboost) & (w.phot_g_n_obs > 0)].copy()
A0 = w.A0_map.fillna(0)
w["MK"] = w.k_m_2mass + 5 * np.log10(w.parallax / 100) - 0.11 * A0
w["JK0"] = (w.j_m_2mass - w.k_m_2mass) - (0.28 - 0.11) * A0
w = w[w.MK < -3]
w["lg"] = np.log10(w.phot_g_n_obs)
w["dK"] = w.MK - (-6.92 - 0.62 * w.mh_xgboost)
for name, d in [("XP wide", w), ("XP wide |dK|<0.3", w[w.dK.abs() < 0.3])]:
    for covs in [["mh_xgboost", "phot_g_mean_mag", "lg"], ["mh_xgboost", "JK0", "phot_g_mean_mag", "lg"]]:
        dd, r = fit(d, covs, "lsp_dom", "MK", -9.0, -3.0, 0.25)
        tag = name + (" + (J-K)0" if "JK0" in covs else "")
        rows.append({"test": tag, "n": len(dd), "slope": r["mh_xgboost"][0], "se": r["mh_xgboost"][1]})
        print(f"{tag:50s} n={len(dd)} beta={r['mh_xgboost'][0]:+.3f}±{r['mh_xgboost'][1]:.3f}" + (f" JK={r['JK0'][0]:+.3f}±{r['JK0'][1]:.3f}" if "JK0" in r else ""))
pd.DataFrame(rows).to_csv(OUT / "referee3_checks.csv", index=False)
# 3. amplitude as covariate: LSP and non-LSP stars compared at the same dominant amplitude
rows2 = []
for name, d, covs in [("APOGEE + log A_dom", p[np.isfinite(p.logA_dom)], ["FE_H", "logA_dom"]),
                      ("APOGEE + log A_dom + Teff", p[np.isfinite(p.logA_dom)], ["FE_H", "logA_dom", "TEFF"])]:
    dd, r = fit(d, covs, "lsp_dom", "MKs_plx", -9.0, -4.5, 0.25)
    rows2.append({"test": name, "n": len(dd), "slope": r["FE_H"][0], "se": r["FE_H"][1]})
    print(f"{name:50s} n={len(dd)} " + " ".join(f"{c}={v:+.3f}±{e:.3f}" for c, (v, e) in r.items()))
pd.DataFrame(rows + rows2).to_csv(OUT / "referee3_checks.csv", index=False)
