"""Audit: independent re-analysis of the APOGEE headline result (beta = -0.36 +- 0.12, 2,723 stars).

Usage: python a04_apogee_reanalysis.py STAR_TABLE.parquet OUT_PREFIX
STAR_TABLE is either the audit's own build (a03_build.py) or the project's
stage4_apogee_stars.parquet; the selection and the fits below never import project code.
Writes OUT_PREFIX_models.csv, OUT_PREFIX_offset_scan.csv, OUT_PREFIX_diag.json
"""
import json
import sys
from pathlib import Path

import healpy as hp
import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, robust_cov, bootstrap, separated_bins, lum_bins  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

src, pre = Path(sys.argv[1]), sys.argv[2]
s = pd.read_parquet(src)
d = base_cuts(s)
d["hp4"] = hp.ang2pix(4, d.ra.to_numpy(), d.dec.to_numpy(), lonlat=True)
d["hp8"] = hp.ang2pix(8, d.ra.to_numpy(), d.dec.to_numpy(), lonlat=True)
d["JK"] = d.J - d.K
d["T3"] = d.TEFF / 1000
y = d.y.to_numpy()
rows = []
diag = {"n": len(d), "n_lsp": int(y.sum()), "source": str(src)}


def fixed_edges(v):  # project convention: 0.25-mag bins from -9, everything brighter in one bin
    e = np.arange(-9.0, -4.5 + 1e-9, 0.25)
    k = np.digitize(v, e)
    _, lab = np.unique(k, return_inverse=True)
    return lab


def run(name, dd, covs, bins="fixed", ridge=0.0, ycol="y", note=""):
    if any(c not in dd for c in covs):
        rows.append({"model": name, "note": "column not available in this table"}); return None
    dd = dd.dropna(subset=covs)
    if len(dd) < 50:
        rows.append({"model": name, "n": len(dd), "note": "too few stars / column empty"}); return None
    yy = dd[ycol].to_numpy(float)
    if bins == "fixed":
        lab = fixed_edges(dd.MKs.to_numpy())
    elif bins == "merged":
        lab = lum_bins(dd.MKs.to_numpy(), 0.25, -9.0, -4.5, min_count=20)
    elif bins == "none":
        lab = None
    else:
        lab = bins(dd)
    X, names, lab = design(dd, covs, bins=lab)
    r = fit_logit(X, yy, names, ridge=ridge)
    b, se = r.coef(covs[0])
    row = {"model": name, "n": len(dd), "n_lsp": int(yy.sum()), "beta": b, "se": se, "z": b / se,
           "converged": r.converged, "iters": r.n_iter, "cond_H": r.cond,
           "sep_bins": len(separated_bins(lab, yy)) if lab is not None else 0, "note": note}
    for c in covs[1:]:
        row[f"{c}"], row[f"{c}_se"] = r.coef(c)
    rows.append(row)
    return r, X, yy, dd


# ---- 1. headline reproduction -------------------------------------------------------
r0, X0, y0, d0 = run("A0 headline, fixed 0.25-mag bins, no ridge", d, ["FE_H"])
run("A0r same with project ridge 1e-4", d, ["FE_H"], ridge=1e-4)
run("A0m bins merged (>=20 stars)", d, ["FE_H"], bins="merged")
run("A0c continuous M_Ks cubic, no bins", d.assign(m1=d.MKs + 6, m2=(d.MKs + 6) ** 2, m3=(d.MKs + 6) ** 3),
    ["FE_H", "m1", "m2", "m3"], bins="none")
run("A0w wider 0.5-mag bins", d, ["FE_H"], bins=lambda x: np.unique(np.digitize(x.MKs, np.arange(-9, -4.5 + 1e-9, 0.5)),
                                                                  return_inverse=True)[1])
# independent library check
glm = sm.GLM(y0, X0, family=sm.families.Binomial()).fit()
i = r0.names.index("FE_H")
diag["statsmodels_beta"], diag["statsmodels_se"] = float(glm.params[i]), float(glm.bse[i])
# robust / clustered standard errors
for lab, g in [("HC0 sandwich", None), ("cluster HEALPix nside4", d0.hp4), ("cluster HEALPix nside8", d0.hp8)]:
    C = robust_cov(X0, y0, r0.beta, None if g is None else g.to_numpy())
    rows.append({"model": f"A0 SE: {lab}", "n": len(d0), "beta": r0.beta[i], "se": np.sqrt(C[i, i]),
                 "z": r0.beta[i] / np.sqrt(C[i, i]), "note": "" if g is None else f"{g.nunique()} clusters"})
if "FIELD" in d0:
    C = robust_cov(X0, y0, r0.beta, d0.FIELD.to_numpy())
    rows.append({"model": "A0 SE: cluster APOGEE field", "n": len(d0), "beta": r0.beta[i], "se": np.sqrt(C[i, i]),
                 "z": r0.beta[i] / np.sqrt(C[i, i]), "note": f"{d0.FIELD.nunique()} fields"})


def beta_idx(idx):
    dd = d0.iloc[idx]
    # merged bins (>=20 stars): fixed sparse bright bins are often all-0/all-1 in a resample,
    # which makes the MLE intercept diverge (the project hides this with a ridge term)
    X, names, _ = design(dd, ["FE_H"], bins=lum_bins(dd.MKs.to_numpy(), 0.25, -9.0, -4.5, min_count=20))
    rr = fit_logit(X, dd.y.to_numpy(), names)
    if not rr.converged:
        raise FloatingPointError
    return rr.coef("FE_H")[0]


for lab, g in [("star bootstrap", np.arange(len(d0))), ("HEALPix nside4 block bootstrap", d0.hp4.to_numpy()),
               ("HEALPix nside8 block bootstrap", d0.hp8.to_numpy())]:
    v, f = bootstrap(beta_idx, g, n_boot=500, seed=2026)
    rows.append({"model": f"A0 SE: {lab}", "n": len(d0), "beta": r0.beta[i], "se": v.std(ddof=1),
                 "z": r0.beta[i] / v.std(ddof=1), "note": f"500 reps, {f} failed; 95% pct [{np.percentile(v, 2.5):.3f},{np.percentile(v, 97.5):.3f}]"})

# ---- 2. confounder models ---------------------------------------------------------------
run("B1 +Teff", d, ["FE_H", "T3"])
run("B2 +logg", d, ["FE_H", "LOGG"])
run("B3 +Teff +logg", d, ["FE_H", "T3", "LOGG"])
run("B4 +J-K", d, ["FE_H", "JK"])
if "nn_age_lowess_correct" in d:
    run("B5 +log age (astroNN)", d.assign(lage=np.log10(d.nn_age_lowess_correct.clip(0.3, 14))), ["FE_H", "lage"])
run("B6 +[alpha/M]", d, ["FE_H", "ALPHA_M"])
run("B7 +[C/Fe]-[O/Fe]", d[(d.O_FE_FLAG == 0)].assign(CO=lambda x: x.C_FE - x.O_FE), ["FE_H", "CO"])
run("B8 +G +log Nobs (detectability)", d.assign(G=d.phot_g_mean_mag - 10, ln=np.log10(d.phot_g_n_obs)), ["FE_H", "G", "ln"])
run("B9 +VSCATTER", d, ["FE_H", "VSCATTER"])
run("C1 lsp_any outcome", d, ["FE_H"], ycol="lsp_any")
run("C2 parallax/err>10", d[d.parallax_over_error > 10], ["FE_H"])
run("C3 RUWE<1.4", d[d.ruwe < 1.4], ["FE_H"])
run("C4 Teff>=3500 (away from grid edge)", d[d.TEFF >= 3500], ["FE_H"])
run("C5 Teff<3500", d[d.TEFF < 3500], ["FE_H"])
run("C6 NVISITS>=3", d[d.NVISITS >= 3], ["FE_H"])
run("C7 a_dom<0.05", d[d.a_dom < 0.05], ["FE_H"])
run("C8 FE_H_SPEC (uncalibrated)", d.rename(columns={"FE_H_SPEC": "FS"}), ["FS"])
run("C9 M_H", d, ["M_H"])
run("C10 RGB tip band -7.5<M_Ks<-5.5", d[d.MKs.between(-7.5, -5.5)], ["FE_H"])
run("C11 |b|>10", d[np.abs(d.b) > 10], ["FE_H"])
run("C12 |b|<10", d[np.abs(d.b) <= 10], ["FE_H"])
run("C13 north (APO 2.5m)", d[d.TELESCOPE == "apo25m"], ["FE_H"])
run("C14 south (LCO 2.5m)", d[d.TELESCOPE == "lco25m"], ["FE_H"])
run("C15 [Fe/H]>-1", d[d.FE_H > -1], ["FE_H"])
run("C16 -0.8<[Fe/H]<0.3 (bulk)", d[d.FE_H.between(-0.8, 0.3)], ["FE_H"])
run("C17 keep 61 stars without A_K (A_K=0)", base_cuts(s, ak_missing="zero"), ["FE_H"])
# parallax zero point: shift all parallaxes (metal-poor stars are farther away)
for zp in [-0.03, -0.015, 0.015, 0.03]:
    dz = base_cuts(s, plx_zp=zp)
    run(f"D zero-point shift {zp:+.3f} mas", dz.assign(JK=dz.J - dz.K), ["FE_H"])

# ---- 3. offset scan: LSP stars' [Fe/H] raised by delta (bias that made them read low) -------------
scan = []
for delta in np.round(np.arange(0, 0.1001, 0.005), 3):
    dd = d.assign(FEc=d.FE_H + delta * d.y)
    X, names, _ = design(dd, ["FEc"], bins=fixed_edges(dd.MKs.to_numpy()))
    rr = fit_logit(X, dd.y.to_numpy(), names)
    b, se = rr.coef("FEc")
    # amplitude-proportional version: delta at the median LSP amplitude, scaling with A_LSP
    if "amp_lsp" in dd:
        a = dd.amp_lsp.where(dd.y == 1)
        sc = (a / a.median()).fillna(0).clip(0, 5)
        dd2 = d.assign(FEc=d.FE_H + delta * sc)
        X2, n2, _ = design(dd2, ["FEc"], bins=fixed_edges(dd2.MKs.to_numpy()))
        b2, se2 = fit_logit(X2, dd2.y.to_numpy(), n2).coef("FEc")
    else:
        b2 = se2 = np.nan
    scan.append({"delta": delta, "beta": b, "se": se, "z": b / se, "beta_amp": b2, "se_amp": se2, "z_amp": b2 / se2})
scan = pd.DataFrame(scan)
scan.to_csv(f"{pre}_offset_scan.csv", index=False)


def crossing(z, thr):
    z = scan[z].to_numpy(); x = scan.delta.to_numpy()
    k = np.flatnonzero(z > thr)
    if len(k) == 0:
        return None
    j = k[0]
    return float(np.interp(thr, [z[j - 1], z[j]], [x[j - 1], x[j]])) if j > 0 else 0.0


for lab, thr in [("z>-3", -3), ("z>-2", -2), ("z>-1", -1), ("beta>0", 0)]:
    diag[f"delta_at_{lab}"] = crossing("z", thr)
    diag[f"delta_amp_at_{lab}"] = crossing("z_amp", thr)
# mean [Fe/H] difference at fixed luminosity (bin-demeaned)
lab = fixed_edges(d.MKs.to_numpy())
dm = d.FE_H - d.groupby(lab).FE_H.transform("mean")
diag["mean_diff_LSP_minus_non_at_fixed_MKs"] = float(dm[d.y == 1].mean() - dm[d.y == 0].mean())
diag["sd_FeH_within_bins"] = float(dm.std())
pd.DataFrame(rows).to_csv(f"{pre}_models.csv", index=False)
json.dump(diag, open(f"{pre}_diag.json", "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(pd.DataFrame(rows)[["model", "n", "n_lsp", "beta", "se", "z", "converged", "sep_bins", "note"]].round(3).to_string())
print(scan.round(3).to_string())
print(json.dumps(diag, indent=1))
