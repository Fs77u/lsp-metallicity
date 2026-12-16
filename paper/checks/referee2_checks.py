"""Second round of referee checks (harsh-referee pass, 2026-12-16).

1. APOGEE headline: can the sample be enlarged without changing the pre-registered model?
   - astroNN spectrophotometric distances instead of parallax (MKs_nn) for the luminosity
   - fainter limit M_K < -4.0
   - restricted to the band around the RGB tip where the XP sample shows the effect (|dK|<0.9)
2. XP wide sample: how much of beta survives the measured XP bias for LSP stars
   (XP reads LSP stars 0.020 +/- 0.005 dex low relative to APOGEE)?
Run: python paper/checks/referee2_checks.py APOGEE_PARQUET STAGE3_STARS_PARQUET
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from referee_checks import fit  # noqa: E402

OUT = Path(__file__).resolve().parent
rows = []


def add(name, d, covs, lum, lo, hi, step, y="lsp_dom"):
    dd, r = fit(d, covs, y, lum, lo, hi, step)
    row = {"test": name, "n": len(dd), "n_lsp": int(dd[y].sum())}
    for c, (v, e) in r.items():
        row[c], row[c + "_se"] = v, e
    rows.append(row)
    print(f"{name:55s} n={len(dd):6d} " + " ".join(f"{c}={v:+.3f}±{e:.3f}" for c, (v, e) in r.items()), flush=True)


s = pd.read_parquet(sys.argv[1])
q = (~s.mc) & (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
    & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
carbon = ((s.C_FE - s.O_FE) > 0.2).fillna(False)
b = s[q & ~carbon].copy()
plx = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)]
add("APOGEE main (pre-registered)", plx, ["FE_H"], "MKs_plx", -9.0, -4.5, 0.25)
nn = b[np.isfinite(b.MKs_nn) & (b.nn_dist_error / b.nn_dist < 0.2) & (b.MKs_nn < -4.5)]
add("APOGEE astroNN distances, M_K<-4.5", nn, ["FE_H"], "MKs_nn", -9.0, -4.5, 0.25)
both = b.copy()
both["MK"] = np.where(both.parallax_over_error > 5, both.MKs_plx, both.MKs_nn)
ok = (both.parallax_over_error > 5) | (np.isfinite(both.MKs_nn) & (both.nn_dist_error / both.nn_dist < 0.2))
both = both[ok & (both.MK < -4.5)]
add("APOGEE parallax or astroNN, M_K<-4.5", both, ["FE_H"], "MK", -9.0, -4.5, 0.25)
add("APOGEE parallax, M_K<-4.0", b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.0)], ["FE_H"], "MKs_plx", -9.0, -4.0, 0.25)
both["dK"] = both.MK - (-6.92 - 0.62 * both.FE_H)
add("APOGEE parallax or astroNN, |dK|<0.9", both[both.dK.abs() < 0.9], ["FE_H"], "MK", -9.0, -4.5, 0.25)
add("APOGEE main + G + log n_obs", plx.assign(lg=np.log10(plx.phot_g_n_obs)), ["FE_H", "phot_g_mean_mag", "lg"], "MKs_plx", -9.0, -4.5, 0.25)

w = pd.read_parquet(sys.argv[2])
w = w[(~w.mc) & (~w.bulge.astype(bool)) & (~w.ell.astype(bool)) & (w.parallax_over_error > 5)
      & np.isfinite(w.k_m_2mass) & np.isfinite(w.mh_xgboost)].copy()
w["MK"] = w.k_m_2mass + 5 * np.log10(w.parallax / 100) - 0.11 * w.A0_map.fillna(0)
w = w[(w.MK < -3) & (w.phot_g_n_obs > 0)]
w["dK"] = w.MK - (-6.92 - 0.62 * w.mh_xgboost)
w["lg"] = np.log10(w.phot_g_n_obs)
for shift in [0.0, 0.015, 0.020, 0.025, 0.03]:
    ww = w.assign(mh=w.mh_xgboost + shift * w.lsp_dom)
    add(f"XP wide, LSP stars shifted +{shift:.3f}", ww, ["mh", "phot_g_mean_mag", "lg"], "MK", -9.0, -3.0, 0.25)
    add(f"XP wide |dK|<0.3, shift +{shift:.3f}", ww[ww.dK.abs() < 0.3], ["mh", "phot_g_mean_mag", "lg"], "MK", -9.0, -3.0, 0.25)
# amplitude-proportional bias: offset grows with LSP amplitude; scale so the mean shift over LSP stars is 0.020
amp = w.amp_lsp.where(w.lsp_dom == 1, 0).fillna(0)
k = 0.020 / amp[w.lsp_dom == 1].mean()
add("XP wide, amplitude-proportional shift (mean 0.020)", w.assign(mh=w.mh_xgboost + k * amp), ["mh", "phot_g_mean_mag", "lg"], "MK", -9.0, -3.0, 0.25)
pd.DataFrame(rows).to_csv(OUT / "referee2_checks.csv", index=False)

# ---- harsh referee (Gemini, round 2) ----
rows = []
# A2: APOGEE sensitivity to a variability-dependent [Fe/H] offset for LSP stars
for shift in [-0.02, 0.0, 0.01, 0.02, 0.03, 0.04]:
    add(f"APOGEE main, LSP stars shifted {shift:+.3f}", plx.assign(fe=plx.FE_H + shift * plx.lsp_dom), ["fe"], "MKs_plx", -9.0, -4.5, 0.25)
# B1: parallax quality and metallicity errors (SIMEX on an assumed 0.05 dex total error)
add("APOGEE plx/err>10", plx[plx.parallax_over_error > 10], ["FE_H"], "MKs_plx", -9.0, -4.5, 0.25)
add("APOGEE plx/err>20", plx[plx.parallax_over_error > 20], ["FE_H"], "MKs_plx", -9.0, -4.5, 0.25)
rng = np.random.default_rng(1)
sig = 0.05
for lam in [0.5, 1.0, 2.0]:
    bs = []
    for _ in range(20):
        dd, r = fit(plx.assign(fe=plx.FE_H + rng.normal(0, np.sqrt(lam) * sig, len(plx))), ["fe"], "lsp_dom", "MKs_plx", -9.0, -4.5, 0.25)
        bs.append(r["fe"][0])
    rows.append({"test": f"SIMEX lambda={lam} (sigma={sig})", "n": len(plx), "fe": np.mean(bs)})
    print(f"SIMEX lambda={lam}: beta={np.mean(bs):+.3f}")
# C3: GC score_lpv distribution vs cluster [Fe/H]
g = pd.read_csv(sys.argv[3])
g = g[g.member.astype(bool) & (g.M_RP < -2)]
g["fbin"] = pd.cut(g.feh, [-2.6, -1.75, -1.25, -0.75, 0.2])
t = g.groupby("fbin", observed=True).agg(n=("score_lpv", "size"), f_ge3=("score_lpv", lambda x: (x >= 3).mean()))
print(t)
t.reset_index().assign(fbin=lambda x: x.fbin.astype(str)).to_csv(OUT / "gc_score_vs_feh.csv", index=False)
pd.DataFrame(rows).to_csv(OUT / "referee2b_checks.csv", index=False)
