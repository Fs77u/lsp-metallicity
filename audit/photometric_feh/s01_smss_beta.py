"""SkyMapper photometric [Fe/H] (Huang+2022) test of the LSP-metallicity trend. Pre-registered in PREREGISTRATION.md.
Usage: python s01_smss_beta.py STAGE3_STARS.parquet SMSS_TSV[,SMSS_TSV...] OUT_PREFIX
SMSS TSVs: VizieR J/ApJ/925/164/catalog, Type=giant, G<15 (asu-tsv from vizier.cfa.harvard.edu)."""
import json, sys
from pathlib import Path
import healpy as hp
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, robust_cov, lum_bins, separated_bins  # noqa: E402

rng = np.random.default_rng(1218)
s3 = pd.read_parquet(sys.argv[1]); pre = sys.argv[3]


def rd(f):
    t = pd.read_csv(f, sep="\t", comment="#", skiprows=[1, 2], dtype=str)
    t = t[t.Gaia.fillna("").str.strip().str.isdigit()].copy()
    t["sid"] = t.Gaia.astype("int64")
    for c in ["Gbp-Grp0", "[Fe/H]", "e_[Fe/H]", "Teff", "E(B-V)sfd", "u-Gbp0", "v-Gbp0", "Gmag"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["f_[Fe/H]"] = t["f_[Fe/H]"].str.strip()
    return t


sm = pd.concat([rd(f) for f in sys.argv[2].split(",")]).drop_duplicates("sid")
sm = sm.rename(columns={"[Fe/H]": "FE", "e_[Fe/H]": "eFE", "f_[Fe/H]": "fFE", "Teff": "TEFF", "Gbp-Grp0": "BR0", "E(B-V)sfd": "EBV"})
out = {"counts": {"smss_giant_rows": int(len(sm))}}

base = s3[~s3.ell.astype(bool) & ~s3.mc.astype(bool) & ~s3.bulge.astype(bool) & (s3.parallax_over_error > 5)].copy()
base["MKs"] = base.k_m_2mass - 0.078 * base.A0_map.fillna(0) + 5 * np.log10(base.parallax / 100)
base["G"] = base.phot_g_mean_mag - 10
base["lnobs"] = np.log10(base.phot_g_n_obs.clip(lower=1)) - 2.8
base["bprp"] = base.phot_bp_mean_mag - base.phot_rp_mean_mag
base["y"] = base.lsp_dom.astype(float)
base["la"] = np.log10(base.a_dom)
d_all = base.merge(sm[["sid", "FE", "eFE", "fFE", "TEFF", "BR0", "EBV"]], left_on="source_id", right_on="sid")
out["counts"]["matched (no ell/mc/bulge, poe>5)"] = int(len(d_all))
d = d_all[np.isfinite(d_all[["FE", "MKs"]]).all(axis=1) & (d_all.MKs < -4.5)].copy()
out["counts"]["main sample M_Ks<-4.5"] = int(len(d)); out["counts"]["LSP"] = int(d.y.sum())
d.drop(columns=[c for c in d.columns if d[c].dtype == object]).to_parquet(pre + "_sample.parquet")

EDGES = np.arange(-9.0, -3.0 + 1e-9, 0.25)


def labs(dd, merged=False):
    if merged:  # sparse/separated bins merged (needed for sandwich SEs); used only as a check
        return lum_bins(dd.MKs.to_numpy(float), 0.25, -9.0, None, 15)
    return np.unique(np.digitize(dd.MKs, EDGES), return_inverse=True)[1]


def fit(dd, covs=("FE",), y="y", key="FE", groups=None, merged=False):
    X, n, _ = design(dd, list(covs), bins=labs(dd, merged or groups is not None))
    yy = dd[y].astype(float).to_numpy()
    r = fit_logit(X, yy, n)
    b, se = r.coef(key)
    res = {"separated_bins": len(separated_bins(labs(dd, merged or groups is not None), yy)), "n": int(len(dd)), "n_lsp": int(yy.sum()), "beta": b, "se": se, "z": b / se, "converged": bool(r.converged)}
    if groups is not None:
        C = robust_cov(X, yy, r.beta, groups)
        i = n.index(key); res["se_cluster"] = float(np.sqrt(C[i, i])); res["z_cluster"] = b / res["se_cluster"]
    return res


def verdict(r):
    return "pass" if r["beta"] < 0 and r["z"] <= -2 else ("gray" if r["beta"] < 0 else "fail")


p1 = fit(d)
p1["diff_from_APOGEE_-0.36_sigma"] = (p1["beta"] + 0.36) / np.hypot(p1["se"], 0.12)
out["P1 main"] = p1 | {"verdict": verdict(p1)}
out["P1 merged bins (check)"] = fit(d, merged=True)
# P2 robustness
d["hp8"] = hp.ang2pix(8, d.ra.to_numpy(), d.dec.to_numpy(), lonlat=True)
out["P2a +G,lnobs"] = fit(d, ("FE", "G", "lnobs"))
out["P2b vb only"] = fit(d[d.fFE == "vb"])
out["P2c EBV<0.15"] = fit(d[d.EBV < 0.15])
out["P2d eFE<0.2"] = fit(d[d.eFE < 0.2])
d3 = d_all[np.isfinite(d_all[["FE", "MKs"]]).all(axis=1) & (d_all.MKs < -3.0)].copy()
out["P2e M_Ks<-3"] = fit(d3)
out["P2f cluster-robust hp8"] = fit(d, groups=d.hp8.to_numpy())
# P3 temperature
out["P3a +Teff(phot)"] = fit(d.assign(T=(d.TEFF - 4100) / 100), ("FE", "T"))
L = d[d.y == 1]; N = d[d.y == 0]
diffs = []
for _, r in L.iterrows():
    m = N[(abs(N.TEFF - r.TEFF) <= 50) & (abs(N.MKs - r.MKs) <= 0.15)]
    if len(m):
        diffs.append(r.FE - m.FE.mean())
diffs = np.array(diffs)
bs = [rng.choice(diffs, len(diffs)).mean() for _ in range(2000)]
out["P3b Teff+-50,MKs+-0.15 matched D"] = {"n_lsp_matched": int(len(diffs)), "D": float(diffs.mean()), "se": float(np.std(bs, ddof=1))}
raw = []
for _, r in L.iterrows():
    m = N[abs(N.MKs - r.MKs) <= 0.15]
    if len(m):
        raw.append(r.FE - m.FE.mean())
raw = np.array(raw); bs = [rng.choice(raw, len(raw)).mean() for _ in range(2000)]
out["P3b' MKs-only matched D (reference)"] = {"n": int(len(raw)), "D": float(raw.mean()), "se": float(np.std(bs, ddof=1))}
# P4 XP on same stars
dx = d[np.isfinite(d.mh_xgboost)].copy(); dx["MH"] = dx.mh_xgboost.astype(float)
out["P4a XP beta same stars"] = fit(dx, ("MH",), key="MH")
out["P4a' SMSS beta same stars"] = fit(dx)
out["P4 corr(FE_SM, XP)"] = float(np.corrcoef(dx.FE, dx.MH)[0, 1])
dx["DEL"] = dx.FE - dx.MH


def ols_lsp(dd, yv="DEL", xv="y"):
    X, n, _ = design(dd, [xv], bins=labs(dd))
    b = np.linalg.lstsq(X, dd[yv].to_numpy(float), rcond=None)[0]
    return float(b[n.index(xv)])


bd = ols_lsp(dx); idx = np.arange(len(dx))
bb = [ols_lsp(dx.iloc[rng.choice(idx, len(idx))]) for _ in range(2000)]
out["P4b Delta(SM-XP) LSP minus nonLSP"] = {"diff": bd, "se": float(np.std(bb, ddof=1)), "mean_Delta": float(dx.DEL.mean())}
# V variability
def slope_amp(dd):
    return ols_lsp(dd, "FE", "la")


Nn = d[d.y == 0]; Ll = d[d.y == 1]
s_non = slope_amp(Nn); s_l = slope_amp(Ll)
bn = [slope_amp(Nn.iloc[rng.choice(len(Nn), len(Nn))]) for _ in range(1000)]
bl = [slope_amp(Ll.iloc[rng.choice(len(Ll), len(Ll))]) for _ in range(1000)]
dla = float(Ll.la.mean() - Nn.la.mean())
shift = s_non * dla
bsh = np.array(bn) * dla
out["V1 slope FE vs log10 amp"] = {"nonLSP": s_non, "nonLSP_se": float(np.std(bn, ddof=1)), "LSP": s_l, "LSP_se": float(np.std(bl, ddof=1))}
out["V2 implied LSP shift"] = {"mean_logamp_LSP_minus_non": dla, "shift": shift, "shift_se": float(np.std(bsh, ddof=1))}


def z_at(delta):
    return fit(d.assign(FE=d.FE + delta * d.y))["z"]


lo, hi = 0.0, 1.0
if z_at(0.0) > -2:
    dcrit = 0.0
else:
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if z_at(mid) <= -2 else (lo, mid)
    dcrit = (lo + hi) / 2
out["V3 delta_crit (LSP FE shift that removes 2 sigma)"] = dcrit
lo, hi = 0.0, 2.0
for _ in range(40):
    mid = (lo + hi) / 2
    bm = fit(d.assign(FE=d.FE + mid * d.y))["beta"]
    lo, hi = (mid, hi) if bm < 0 else (lo, mid)
out["V3 delta_zero (shift that makes beta=0)"] = (lo + hi) / 2
# the variability bias would make LSP stars read LOW (positive delta needed to undo); only a negative shift mimics the pillar
mimic = -shift
if dcrit == 0:
    vv = "n/a (P1 not significant)"
elif mimic < dcrit / 2:
    vv = "variability cannot explain"
elif mimic < dcrit:
    vv = "gray"
else:
    vv = "variability can explain"
out["V verdict"] = vv
# W window (collider) test on the XP sample, no SMSS needed
r_ratio = float(np.median((d_all.bprp - d_all.BR0) / d_all.A0_map))
w = base[np.isfinite(base.mh_xgboost) & (base.MKs < -4.5) & (base.dec < 2)].copy()
w["MH"] = w.mh_xgboost.astype(float); w["c0"] = w.bprp - r_ratio * w.A0_map
out["W r=(BPRP-BR0)/A0"] = r_ratio
out["W XP all (dec<2)"] = fit(w, ("MH",), key="MH")
out["W XP window c0<=1.62"] = fit(w[w.c0 <= 1.62], ("MH",), key="MH")
out["W XP outside window"] = fit(w[w.c0 > 1.62], ("MH",), key="MH")
wa, ww = out["W XP all (dec<2)"], out["W XP window c0<=1.62"]
out["W window minus all (sigma, window se)"] = (ww["beta"] - wa["beta"]) / ww["se"]
json.dump(out, open(pre + ".json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
