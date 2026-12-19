"""Audit: hierarchical Bayesian logistic model and an explicit H0 / H1 / H2 comparison (APOGEE sample).

H0: no physical link (Delta_phys = 0, no bias).  H1: Delta_phys != 0.  H2: the observed difference is a
metallicity bias of LSP stars (Delta_phys = 0, delta_bias != 0).
In the field the logistic slope beta is (to first order) the mean [Fe/H] difference D between LSP and
non-LSP stars at fixed M_Ks divided by the within-bin variance; D = Delta_phys + delta_bias, so the field
data alone cannot separate H1 from H2 (they only measure the sum). The comparison therefore needs an
external constraint on delta_bias; we use the paper's own direct measurements.
Usage: python a05_bayes_h0h1h2.py STAR_TABLE.parquet OUT_PREFIX [--no-mcmc]
"""
import json, sys
from pathlib import Path
import healpy as hp
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.sample import base_cuts  # noqa: E402

s = pd.read_parquet(sys.argv[1]); pre = sys.argv[2]
if "score_lpv" in s:
    s = s[s.score_lpv >= 3]
d = base_cuts(s)
E = np.arange(-9.0, -4.5 + 1e-9, 0.25)
d["bin"] = np.unique(np.digitize(d.MKs, E), return_inverse=True)[1]
d["reg"] = pd.factorize(hp.ang2pix(4, d.ra.to_numpy(), d.dec.to_numpy(), lonlat=True))[0]
out = {"n": len(d)}

# ---- D: mean [Fe/H](LSP) - [Fe/H](non-LSP) at fixed M_Ks bin (stratified, bin-size weighted) -------
def D_of(dd):
    g = dd.groupby(["bin", "y"]).FE_H.mean().unstack()
    w = dd.groupby("bin").size()
    ok = g.notna().all(axis=1)
    return float(np.average((g[1] - g[0])[ok], weights=w[ok]))
D = D_of(d)
rng = np.random.default_rng(1)
Db = [D_of(d.iloc[rng.integers(0, len(d), len(d))]) for _ in range(2000)]
sD = float(np.std(Db, ddof=1))
out["D_obs"], out["D_se"] = D, sD

# ---- H0/H1/H2 with external bias constraints ----------------------------------------------------
priors = {
    "none (bias assumed exactly 0)": (0.0, 1e-6),
    "APOGEE within-GC, 41 stars: -0.03+-0.06": (-0.03, 0.06),
    "XP within-cluster: +0.03+-0.04 (transferred to APOGEE)": (0.03, 0.04),
    "combined APOGEE-GC + XP-cluster": None,
    "hypothetical future constraint +-0.01": (0.0, 0.01),
}
w1, w2 = 1 / 0.06**2, 1 / 0.04**2
priors["combined APOGEE-GC + XP-cluster"] = ((-0.03 * w1 + 0.03 * w2) / (w1 + w2), (w1 + w2) ** -0.5)
tau = 0.05  # prior width of a physical Delta under H1 (|Delta| of a few 0.01 dex)
comp = {}
for k, (mu, sd) in priors.items():
    var0 = sD**2 + sd**2
    dphys, sdp = D - mu, np.sqrt(var0)
    L0 = stats.norm.pdf(D, mu, np.sqrt(var0))                 # H0/H2 (no physical effect)
    L1 = stats.norm.pdf(D, mu, np.sqrt(var0 + tau**2))        # H1 (physical effect, prior N(0,tau))
    comp[k] = {"Delta_phys": dphys, "sd": sdp, "z": dphys / sdp, "BF10": L1 / L0}
out["bias_priors"] = comp
# what bias uncertainty would be needed to keep a 3-sigma physical effect if the bias prior is centred on 0?
out["max_bias_sd_for_3sigma"] = float(np.sqrt(max((abs(D) / 3) ** 2 - sD**2, 0)))
out["max_bias_sd_for_2sigma"] = float(np.sqrt(max((abs(D) / 2) ** 2 - sD**2, 0)))

# ---- hierarchical Bayesian logistic regression --------------------------------------------------
if "--no-mcmc" not in sys.argv:
    import pymc as pm
    x = (d.FE_H - d.FE_H.mean()).to_numpy()
    with pm.Model():
        nb, nr = int(d.bin.max()) + 1, int(d.reg.max()) + 1
        s_a = pm.HalfNormal("s_a", 0.5)
        a0 = pm.Normal("a0", 0, 2)
        steps = pm.Normal("steps", 0, 1, shape=nb - 1)
        alpha = pm.Deterministic("alpha", a0 + pm.math.concatenate([[0.0], pm.math.cumsum(steps * s_a)]))
        s_u = pm.HalfNormal("s_u", 0.5)
        u = pm.Normal("u_raw", 0, 1, shape=nr) * s_u
        beta = pm.Normal("beta", 0, 2)
        eta = alpha[d.bin.to_numpy()] + u[d.reg.to_numpy()] + beta * x
        pm.Bernoulli("y", logit_p=eta, observed=d.y.to_numpy())
        tr = pm.sample(1000, tune=1000, chains=4, cores=4, random_seed=11, progressbar=False, target_accept=0.97)
    bpost = tr.posterior["beta"].values.ravel()
    su = tr.posterior["s_u"].values.ravel()
    import arviz as az
    summ = az.summary(tr, var_names=["beta", "s_a", "s_u"])
    out["hier_bayes"] = {"beta_mean": float(bpost.mean()), "beta_sd": float(bpost.std()),
                         "beta_95": [float(np.percentile(bpost, 2.5)), float(np.percentile(bpost, 97.5))],
                         "P(beta<0)": float((bpost < 0).mean()), "s_u_median": float(np.median(su)),
                         "rhat_max": float(summ.r_hat.max()), "ess_bulk_min": float(summ.ess_bulk.min())}
json.dump(out, open(f"{pre}_bayes.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
