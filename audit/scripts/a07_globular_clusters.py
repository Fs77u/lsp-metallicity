"""Audit: globular-cluster test (paper: beta = -1.05 +- 0.23, 394 stars, 101 clusters).

Input: results/stage2_massloss/gc_lpv_members.csv (project table; membership not redone here).
Checks: independent refit; cluster random-intercept GLMM (Laplace via statsmodels BinomialBayesMixedGLM);
leave-one-cluster-out influence; the amplitude confound (metal-rich GC LPVs pulsate with larger
amplitude, which makes an LSP less often the DOMINANT period -> same sign as the claimed effect);
amplitude-restricted subsamples; score_lpv dependence.
Usage: python a07_globular_clusters.py GC_MEMBERS.csv OUT_PREFIX
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.genmod.bayes_mixed_glm import BinomialBayesMixedGLM
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, bootstrap, lum_bins  # noqa: E402

d = pd.read_csv(sys.argv[1]); pre = sys.argv[2]
d = d[d.member & ~d.ell & np.isfinite(d.feh) & np.isfinite(d.M_RP) & (d.M_RP < -2)].copy()
d["la"] = np.log10(d.a_dom.clip(0.003))
E = np.arange(-5.0, -2.0 + 1e-9, 0.5)
rows = []


def fit(dd, covs=("feh",), y="lsp_dom"):
    # 0.5-mag M_RP bins as in the project, but sparse bins (<15 stars) merged so that a bootstrap
    # resample does not produce an all-0/all-1 bin (diverging intercept)
    lab = lum_bins(dd.M_RP.to_numpy(), 0.5, -5.0, -2.0, min_count=15)
    X, names, _ = design(dd, list(covs), bins=lab)
    return fit_logit(X, dd[y].to_numpy(float), names, maxiter=300)


def add(name, dd, covs=("feh",), y="lsp_dom", nboot=1000):
    r = fit(dd, covs, y)
    b, se = r.coef("feh")
    def f(idx):
        rr = fit(dd.iloc[idx], covs, y)
        return rr.coef("feh")[0] if rr.converged else np.nan
    v, fails = bootstrap(f, dd.cluster.to_numpy(), n_boot=nboot, seed=7)
    row = dict(model=name, n=len(dd), n_lsp=int(dd[y].sum()), n_cl=dd.cluster.nunique(), beta=b, se_hess=se,
               se_clboot=v.std(ddof=1), boot_fail=fails, p_boot_gt0=float((v > 0).mean()), converged=r.converged)
    for c in covs[1:]:
        row[c], row[c + "_se"] = r.coef(c)
    rows.append(row)
    print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in row.items()}, flush=True)


s3 = d[d.score_lpv >= 3]
add("G1 reproduce main", s3)
add("G2 lsp_any", s3, y="lsp_any")
add("G3 + log A_dom", s3, ("feh", "la"))
add("G4 A_dom<0.1", s3[s3.a_dom < 0.1])
add("G5 A_dom<0.05", s3[s3.a_dom < 0.05])
add("G6 lsp_any & A_dom<0.1", s3[s3.a_dom < 0.1], y="lsp_any")
add("G7 [Fe/H]<-1 only", s3[s3.feh < -1])
add("G8 [Fe/H]>-1 only", s3[s3.feh > -1])
add("G9 score>=2", d[d.score_lpv >= 2])
add("G10 score>=1", d)
# leave-one-cluster-out
lo = []
for c in s3.cluster.unique():
    r = fit(s3[s3.cluster != c]); lo.append((c, r.coef("feh")[0]))
lo = pd.DataFrame(lo, columns=["cluster_left_out", "beta"]).sort_values("beta")
lo.to_csv(f"{pre}_gc_loo.csv", index=False)
# GLMM with cluster random intercept (variational Bayes, statsmodels)
lab = lum_bins(s3.M_RP.to_numpy(), 0.5, -5.0, -2.0, min_count=15)
Xf, names, _ = design(s3, ["feh"], bins=lab)
Z = pd.get_dummies(s3.cluster).to_numpy(float)
m = BinomialBayesMixedGLM(s3.lsp_dom.astype(float).to_numpy(), Xf, Z, np.zeros(Z.shape[1], int))
vb = m.fit_vb()
i = names.index("feh")
glmm = {"beta": float(vb.fe_mean[i]), "sd": float(vb.fe_sd[i]), "log_sd_cluster": float(vb.vcp_mean[0])}
# amplitude-metallicity relation in GCs (non-LSP and LSP separately, at fixed M_RP)
amp = {}
for g, dd in [("nonLSP", s3[~s3.lsp_dom]), ("LSP", s3[s3.lsp_dom])]:
    o = sm.OLS(dd.la, sm.add_constant(dd[["feh", "M_RP"]])).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(dd.cluster)[0]})
    amp[g] = (float(o.params["feh"]), float(o.bse["feh"]))
out = {"glmm_vb": glmm, "dlogA_dFeH_clusterrobust": amp,
       "loo_min": lo.iloc[0].to_dict(), "loo_max": lo.iloc[-1].to_dict()}
pd.DataFrame(rows).to_csv(f"{pre}_gc_models.csv", index=False)
json.dump(out, open(f"{pre}_gc.json", "w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
