"""Referee re-analysis on the v4 survey samples (read-only inputs). Writes JSON to argv[1]."""
import sys, json
import numpy as np, pandas as pd
AUD = "/home/claude/fs77u/lsp-metallicity/audit"
sys.path.insert(0, AUD); sys.path.insert(0, AUD + "/referee5")
from t_common import beta, ivw, apuls, EDGES
from auditlib.lspclass import split_fourier
from auditlib.sample import base_cuts
from auditlib.logit import fit_logit, design
INP = "/mnt/project-files/lsp-theory/inputs/"
rng = np.random.default_rng(1219)

def attach(D, sids, L):
    m = {int(s): (f, a) for s, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude)}
    D = D.copy(); D["PA"] = [split_fourier(*m[int(s)])[:2] if int(s) in m else (np.array([]), np.array([])) for s in sids]
    return D

A = pd.read_parquet(INP + "apogee_build.parquet"); A = A[A.score_lpv >= 3]
A = base_cuts(A).rename(columns={"FE_H": "FE"})
A["PA"] = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
A["RA"], A["DE"] = A.ra, A.dec
G = pd.read_parquet(INP + "h03_sample.parquet").rename(columns={"teff": "TEFF"}); G["sid"] = G.gaiadr3_source_id.astype(np.int64)
G = attach(G, G.source_id, pd.read_parquet(INP + "galah_lpv.parquet")); G["RA"], G["DE"] = G.ra, G.dec
N = pd.read_parquet(INP + "dr19_new_noflag_with_aspcap.parquet"); N["sid"] = N.sid.astype(np.int64)
N = attach(N, N.sid, pd.read_parquet(INP + "lpv_cache_v10.parquet")); N["RA"], N["DE"] = N.ra, N.dec
N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
S = {"APOGEE": A, "GALAH": G, "DR19_noflag": N, "DR19_prereg": N[~N.flagged]}
out = {"reproduce": {k: beta(D) for k, D in S.items()}}

def cls(PA, f):
    P, Am = PA; ok = np.isfinite(P) & np.isfinite(Am) & (P > 0); P, Am = P[ok], Am[ok]
    if len(P) == 0: return 0., 0., np.nan, np.nan, np.nan
    reg = (Am < 0.35) & (Am < f * 1e-7 * P ** 2.5); i = np.argmax(Am)
    alsp = Am[reg].max() if reg.any() else np.nan; ap = Am[~reg].max() if (~reg).any() else 0.
    r = Am[i] / (1e-7 * P[i] ** 2.5)
    return float(reg[i]), float(reg.any()), alsp, ap, r

# (1) beta(f) and recovery of the published label at f=1
fg = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0]
bf = {}
for k, D in S.items():
    row = {}
    for f in fg:
        y = np.array([cls(pa, f)[0] for pa in D.PA]); row[str(f)] = beta(D.assign(yf=y), y="yf")
    bf[k] = row
    y1 = np.array([cls(pa, 1.0)[0] for pa in D.PA]); bf[k]["agreement_with_published_y_at_f1"] = float((y1 == D.y.to_numpy()).mean())
out["beta_vs_f"] = bf

# (2) hurdle decomposition and boundary proximity
hd = {}
def ols_bins(d, ycol, covs):
    lab = np.unique(np.digitize(d.MKs, EDGES), return_inverse=True)[1]
    X = np.column_stack([np.eye(lab.max() + 1)[lab]] + [d[c].to_numpy(float) for c in covs]); y = d[ycol].to_numpy(float)
    XtX = np.linalg.pinv(X.T @ X); b = XtX @ X.T @ y; e = y - X @ b; V = XtX @ (X.T * e ** 2) @ X @ XtX
    j = X.shape[1] - len(covs); return {"n": int(len(d)), "coef": float(b[j]), "se": float(np.sqrt(V[j, j]))}
for k, D in S.items():
    v = np.array([cls(pa, 1.0) for pa in D.PA], dtype=float)
    D = D.assign(yd=v[:, 0], ya=v[:, 1], Al=v[:, 2], Ap=v[:, 3], r=v[:, 4])
    pres = D[D.ya == 1]; both = pres[pres.Ap > 0].assign(lap=lambda d: np.log10(d.Ap.clip(1e-4)), lal=lambda d: np.log10(d.Al))
    D2 = D.assign(ya01=((D.ya == 1) & (D.Al >= 0.01)).astype(float))
    hd[k] = {"dominant (paper outcome)": beta(D, y="yd"),
             "occurrence: any period in LSP region": beta(D, y="ya"),
             "occurrence with A_LSP>=0.01 mag (detectability floor)": beta(D2, y="ya01"),
             "fraction with LSP present": float(D.ya.mean()), "fraction dominant": float(D.yd.mean()),
             "amplitude: dlog10A_LSP/d[Fe/H] among present": ols_bins(pres.assign(lal=np.log10(pres.Al)), "lal", ["FE"]),
             "dominance | present, A_puls>0": beta(both, y="yd"),
             "dominance | present, A_puls>0, +logA_puls": beta(both, y="yd", covs=("FE", "lap")),
             "dominance | present, A_puls>0, +logA_puls+logA_LSP": beta(both, y="yd", covs=("FE", "lap", "lal")),
             "share of present with A_puls=0 (LSP-only)": float((pres.Ap == 0).mean()),
             "exclude dominant periods 0.5<A/boundary<1": beta(D[~((D.r > 0.5) & (D.r < 1.0))], y="yd"),
             "exclude 0.8<A/boundary<1.25": beta(D[~((D.r > 0.8) & (D.r < 1.25))], y="yd"),
             "median [Fe/H] of dominant LSP stars at 0.5-1 x boundary vs <0.5": [float(D.FE[(D.yd == 1) & (D.r > 0.5)].median()), float(D.FE[(D.yd == 1) & (D.r <= 0.5)].median())],
             "n dominant LSP at 0.5-1 x boundary / <0.5": [int(((D.yd == 1) & (D.r > 0.5)).sum()), int(((D.yd == 1) & (D.r <= 0.5)).sum())]}
out["hurdle"] = hd

# (3) cluster-robust SE by 10x10 deg RA/Dec cells
cr = {}
for k, D in S.items():
    d = D.dropna(subset=["MKs", "FE", "y"]); lab = np.unique(np.digitize(d.MKs, EDGES), return_inverse=True)[1]
    X, names, _ = design(d, ["FE"], bins=lab); y = d.y.to_numpy(float); r = fit_logit(X, y, names); X = np.asarray(X, float)
    p = 1 / (1 + np.exp(-X @ r.beta)); cell = (np.floor(d.RA / 10) * 100 + np.floor((d.DE + 90) / 10)).to_numpy()
    sc = X * (y - p)[:, None]; Bm = np.zeros((X.shape[1],) * 2)
    for c in np.unique(cell):
        s = sc[cell == c].sum(0); Bm += np.outer(s, s)
    V = r.cov @ Bm @ r.cov; j = names.index("FE"); g = len(np.unique(cell))
    cr[k] = {"beta": float(r.beta[j]), "se_model": float(np.sqrt(r.cov[j, j])), "se_cluster": float(np.sqrt(V[j, j] * g / (g - 1))), "n_cells": int(g)}
out["cluster_robust"] = cr

# (4) Delta-K coupling: beta=0 truth in true Delta K, noisy [Fe/H]
def fitK(d, kcol, fe):
    lab = np.unique(np.digitize(d[kcol], np.arange(-3.0, 3.0 + 1e-9, 0.25)), return_inverse=True)[1]
    X, names, _ = design(d.assign(FEx=fe), ["FEx"], bins=lab); r = fit_logit(X, d.ysim.to_numpy(float), names); return r.coef("FEx")[0]
dk = {}
for k in ["APOGEE", "GALAH", "DR19_noflag"]:
    D = S[k].dropna(subset=["MKs", "FE", "y"]).copy(); D["DKt"] = D.MKs + 6.92 + 0.62 * D.FE
    lab = np.unique(np.digitize(D.DKt, np.arange(-3.0, 3.0 + 1e-9, 0.25)), return_inverse=True)[1]
    pbin = pd.Series(D.y.to_numpy()).groupby(lab).transform("mean").clip(0.02, 0.98).to_numpy()
    res = {}
    for sig in [0.05, 0.1, 0.2]:
        bK, bM = [], []
        for _ in range(100):
            D["ysim"] = (rng.random(len(D)) < pbin).astype(float); fe = D.FE + rng.normal(0, sig, len(D))
            D["DKo"] = D.MKs + 6.92 + 0.62 * fe; bK.append(fitK(D, "DKo", fe))
            D["MKo"] = D.MKs; bM.append(fitK(D.assign(MKo=D.MKs + 0.0), "MKo", fe))
        res[str(sig)] = {"spurious beta, Delta-K bins (mean, sd)": [float(np.mean(bK)), float(np.std(bK))],
                         "same truth, M_Ks bins (mean, sd)": [float(np.mean(bM)), float(np.std(bM))]}
    dk[k] = res
    # observed: M_Ks vs Delta K, tip slopes
    obs = {}
    for ts in [-0.4, -0.62, -0.8]:
        D["DK"] = D.MKs + 6.92 - ts * D.FE * -1 if False else D.MKs - (-6.92 + ts * D.FE)
        lab = np.unique(np.digitize(D.DK, np.arange(-3.0, 3.0 + 1e-9, 0.25)), return_inverse=True)[1]
        X, names, _ = design(D, ["FE"], bins=lab); obs["DeltaK tip slope %s" % ts] = fit_logit(X, D.y.to_numpy(float), names).coef("FE")
    for w in [0.15, 0.25, 0.5]:
        lab = np.unique(np.digitize(D.MKs, np.arange(-9.0, -4.5 + 1e-9, w)), return_inverse=True)[1]
        X, names, _ = design(D, ["FE"], bins=lab); obs["M_Ks bin width %s" % w] = fit_logit(X, D.y.to_numpy(float), names).coef("FE")
    dk[k]["observed"] = obs
out["deltaK"] = dk
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float)[:20000])
