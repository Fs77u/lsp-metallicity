"""Follow-up test 3 (pre-registered in PREREGISTRATION.md): Teff+luminosity matched comparison and the
sign reversal of beta for Teff < 3500 K.

Usage: python f03_teff_match.py APOGEE_TABLE STAGE3_STARS KINEMATICS OUT.json
APOGEE_TABLE is an a03 build (fresh Gaia rows preferred).
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

rng = np.random.default_rng(20261218)
NB = 2000


def match_diff(x_l, x_c, f_l, f_c, tol, chunk=200):
    """Each LSP star vs ALL non-LSP stars inside the box |dx_k| < tol_k. Returns per-LSP differences, the
    number of controls per matched LSP star, and the mask of LSP stars that have >= 1 control.
    Processed in chunks so that the neighbour lists of the large XP sample are never all held in memory."""
    sc = np.asarray(tol, float)
    tree = cKDTree(x_c / sc)
    diffs, ncon, keep = [], [], np.zeros(len(x_l), bool)
    for s0 in range(0, len(x_l), chunk):
        lists = tree.query_ball_point(x_l[s0:s0 + chunk] / sc, r=1.0 - 1e-12, p=np.inf)
        for j, c in enumerate(lists):
            if len(c):
                keep[s0 + j] = True; diffs.append(f_l[s0 + j] - f_c[c].mean()); ncon.append(len(c))
    return np.array(diffs), np.array(ncon), keep


def boot_mean(v, nb=NB):
    b = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(nb)])
    return float(v.mean()), float(b.std(ddof=1))


def boot_both(x_l, x_c, f_l, f_c, tol, nb=500):
    """Sensitivity: resample LSP and non-LSP stars independently (controls not held fixed)."""
    vals = []
    for _ in range(nb):
        il = rng.integers(0, len(f_l), len(f_l)); ic = rng.integers(0, len(f_c), len(f_c))
        d, _, _ = match_diff(x_l[il], x_c[ic], f_l[il], f_c[ic], tol)
        vals.append(d.mean())
    return float(np.std(vals, ddof=1))


def logit_beta(df, met, lum, extra=(), min_count=15):
    b = lum_bins(df[lum].to_numpy(float), 0.25, -9.0, None, min_count)
    X, n, _ = design(df, [met, *extra], bins=b)
    r = fit_logit(X, df.y.to_numpy(float), n)
    return {"n": int(len(df)), "n_lsp": int(df.y.sum()), "beta": r.coef(met)[0], "se": r.coef(met)[1],
            "converged": bool(r.converged)}


out = {}
s = pd.read_parquet(sys.argv[1])
if "score_lpv" in s:
    s = s[s.score_lpv >= 3]
d = base_cuts(s)
d["JK0_akt"] = (d.J - d.K) - 1.5 * np.clip(d.AK_TARG.astype(float), 0, None)  # E(J-K) = (A_J/A_K - 1) A_K, A_J/A_K = 2.5
# NOTE (found while running): AK_TARG comes from the RJCE colour H-[4.5], whose intrinsic value is redder for
# cool M giants, so AK_TARG-dereddened J-K runs the WRONG way with Teff below 3700 K. The pre-registered J-Ks
# calibration therefore uses the same 3-D-map reddening as the XP sample (A0_map, E(J-K)=0.165 A0); the
# AK_TARG version is kept as a sensitivity line.
_w0 = pd.read_parquet(sys.argv[2], columns=["source_id", "A0_map", "j_m_2mass", "k_m_2mass"])
d = d.merge(_w0[["source_id", "A0_map"]], on="source_id", how="left")
d["JK0"] = (d.J - d.K) - 0.165 * d.A0_map
d["JK_raw"] = d.J - d.K
out["apogee_with_A0_map"] = int(np.isfinite(d.A0_map).sum())
L, C = d[d.y == 1], d[d.y == 0]
out["apogee_n"] = int(len(d)); out["apogee_n_lsp"] = int(d.y.sum())

# ---- 3a (main): |dTeff|<50 K and |dM_Ks|<0.15
x_l = L[["TEFF", "MKs"]].to_numpy(float); x_c = C[["TEFF", "MKs"]].to_numpy(float)
diffs, lists, keep = match_diff(x_l, x_c, L.FE_H.to_numpy(), C.FE_H.to_numpy(), (50, 0.15))
m, se = boot_mean(diffs)
out["3a"] = {"D_match": m, "se": se, "z": m / se, "n_lsp_matched": int(keep.sum()), "n_lsp": int(len(L)),
             "median_controls": float(np.median(lists)),
             "se_resample_both(sensitivity, 500)": boot_both(x_l, x_c, L.FE_H.to_numpy(), C.FE_H.to_numpy(), (50, 0.15)),
             "verdict": "pass" if m < 0 and m / se <= -2 else ("fail" if m >= 0 else "gray")}
# by Teff band (descriptive)
band = {}
Tl = L.TEFF.to_numpy()[keep]
for lo, hi in [(3200, 3500), (3500, 3700), (3700, 3900), (3900, 4500)]:
    dd = diffs[(Tl >= lo) & (Tl < hi)]
    if len(dd) > 5:
        band[f"{lo}-{hi}"] = dict(zip(["D", "se"], boot_mean(dd, 1000))) | {"n": int(len(dd))}
out["3a_by_teff"] = band
# ---- 3b: J-Ks matching (APOGEE)
for col in ["JK0", "JK0_akt", "JK_raw"]:
    xl = L[[col, "MKs"]].to_numpy(float); xc = C[[col, "MKs"]].to_numpy(float)
    ok_l, ok_c = np.isfinite(xl).all(1), np.isfinite(xc).all(1)
    dj, lj, kj = match_diff(xl[ok_l], xc[ok_c], L.FE_H.to_numpy()[ok_l], C.FE_H.to_numpy()[ok_c], (0.03, 0.15))
    m, se = boot_mean(dj)
    out[f"3b_apogee_{col}"] = {"D_match": m, "se": se, "z": m / se, "n_lsp_matched": int(kj.sum())}
# ---- XP wide sample (same construction as a08)
w = pd.read_parquet(sys.argv[2]); k = pd.read_parquet(sys.argv[3])
w = w.merge(k[["source_id", "radial_velocity"]], on="source_id", how="left")
w = w[~w.ell.astype(bool) & ~w.bulge.astype(bool) & (w.parallax_over_error > 5) & np.isfinite(w.radial_velocity)].copy()
w["mh"] = w.mh_xgboost.astype(float)
w["M_Ks"] = w.k_m_2mass - 0.078 * w.A0_map.fillna(0) + 5 * np.log10(w.parallax / 100)
w["JK0"] = (w.j_m_2mass - w.k_m_2mass) - (0.243 - 0.078) * w.A0_map.fillna(0)
w["G"] = w.phot_g_mean_mag - 10; w["lnobs"] = np.log10(w.phot_g_n_obs) - 2.8
w = w[np.isfinite(w[["mh", "M_Ks", "G", "lnobs", "JK0"]]).all(axis=1) & (w.M_Ks < -3.0)].copy()
w["y"] = w.lsp_dom.astype(float)
Lw, Cw = w[w.y == 1], w[w.y == 0]
dw, lw, kw = match_diff(Lw[["JK0", "M_Ks"]].to_numpy(float), Cw[["JK0", "M_Ks"]].to_numpy(float),
                        Lw.mh.to_numpy(), Cw.mh.to_numpy(), (0.02, 0.1))
m, se = boot_mean(dw)
out["3b_xp_JK"] = {"D_match": m, "se": se, "z": m / se, "n_lsp_matched": int(kw.sum()), "n_lsp": int(len(Lw)), "n": int(len(w))}
dw0, _, _ = match_diff(Lw[["M_Ks"]].to_numpy(float), Cw[["M_Ks"]].to_numpy(float), Lw.mh.to_numpy(), Cw.mh.to_numpy(), (0.1,))
out["3b_xp_MKs_only(reference)"] = dict(zip(["D_match", "se"], boot_mean(dw0, 300)))

# ---- 3c cool stars
cool = d[d.TEFF < 3500].copy()
r = {"ASPCAP_FE_H": logit_beta(cool, "FE_H", "MKs")}
cx = cool[np.isfinite(cool.mh_xgboost.astype(float))].copy(); cx["mhx"] = cx.mh_xgboost.astype(float)
r["(i) same stars, XP mh_xgboost"] = logit_beta(cx, "mhx", "MKs")
r["(i) same stars with XP, ASPCAP FE_H"] = logit_beta(cx, "FE_H", "MKs")
# (ii) J-Ks threshold equivalent to Teff = 3500 K, calibrated on APOGEE (robust linear fit Teff vs (J-K)0)
g = d[np.isfinite(d.JK0) & d.TEFF.between(3300, 3800)]
co = np.polyfit(g.TEFF, g.JK0, 1)  # J-K on Teff (Teff is the precise variable)
jk_thr = float(np.polyval(co, 3500))
r["JK0 vs Teff slope per 100 K"] = float(co[0] * 100)
r["JK0 threshold for Teff=3500"] = jk_thr
r["  check: frac of APOGEE Teff<3500 with JK0>thr"] = float((d.JK0[d.TEFF < 3500] > jk_thr).mean())
wc = w[w.JK0 > jk_thr]
r["(ii) XP wide, JK0>thr, mh_xgboost (+G, lognobs)"] = logit_beta(wc, "mh", "M_Ks", extra=("G", "lnobs"))
r["(ii) XP wide, JK0<=thr (reference)"] = logit_beta(w[w.JK0 <= jk_thr], "mh", "M_Ks", extra=("G", "lnobs"))
# (iii) diagnostics, LSP vs non-LSP among cool APOGEE stars
diag = {}
for c in ["ASPCAP_CHI2", "FE_H_ERR", "a_dom", "MKs", "TEFF", "LOGG", "VSCATTER", "SNR", "C_FE", "O_FE", "FE_H"]:
    if c in cool:
        a1, a0 = cool.loc[cool.y == 1, c].astype(float), cool.loc[cool.y == 0, c].astype(float)
        diag[c] = {"LSP_median": float(a1.median()), "nonLSP_median": float(a0.median())}
diag["n_LSP/nonLSP"] = [int((cool.y == 1).sum()), int((cool.y == 0).sum())]
diag["corr(FE_H, mh_xgboost) LSP/nonLSP"] = [float(cx[cx.y == 1][["FE_H", "mhx"]].corr().iloc[0, 1]),
                                            float(cx[cx.y == 0][["FE_H", "mhx"]].corr().iloc[0, 1])]
diag["median(FE_H - mh_xgboost) LSP/nonLSP"] = [float((cx.FE_H - cx.mhx)[cx.y == 1].median()),
                                               float((cx.FE_H - cx.mhx)[cx.y == 0].median())]
r["(iii)"] = diag
b0 = 0.87
bi, si = r["(i) same stars, XP mh_xgboost"]["beta"], r["(i) same stars, XP mh_xgboost"]["se"]
bii, sii = r["(ii) XP wide, JK0>thr, mh_xgboost (+G, lognobs)"]["beta"], r["(ii) XP wide, JK0>thr, mh_xgboost (+G, lognobs)"]["se"]
art = lambda b, s: (b < 0) or (abs(b - b0) / s >= 2)  # noqa: E731
if art(bi, si) and art(bii, sii):
    v = "ASPCAP artefact"
elif bi / si >= 2 and bii / sii >= 2:
    v = "real reversal"
else:
    v = "undetermined"
r["verdict"] = v
out["3c"] = r
json.dump(out, open(sys.argv[4], "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
