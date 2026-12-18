"""Audit: is the i.i.d. assumption OK for the 174,290-star Gaia XP sample?

Rebuilds the 'poe5 T0 pooled' sample of scripts/stage4_disk_halo/03_analysis.py from the shared tables
(stage3_agb/stage3_stars.parquet + stage4_disk_halo/kinematics_gaia.parquet), then compares the
inverse-Hessian SE with cluster-robust and spatial block-bootstrap SEs, tests residual spatial
correlation, and re-fits with sky-pixel fixed effects (beta measured only WITHIN sky pixels).
Usage: python a06_xp_spatial.py STAGE3_STARS KINEMATICS OUT_PREFIX
"""
import json, sys
from pathlib import Path
import healpy as hp
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, robust_cov, bootstrap  # noqa: E402

s = pd.read_parquet(sys.argv[1]); k = pd.read_parquet(sys.argv[2]); pre = sys.argv[3]
s = s.merge(k[["source_id", "radial_velocity", "pop_kin"]], on="source_id", how="left")
s["has_rv"] = np.isfinite(s.radial_velocity)
d = s[~s.ell.astype(bool) & ~s.bulge.astype(bool) & (s.parallax_over_error > 5) & s.has_rv].copy()
d["mh"] = d.mh_xgboost.astype(float)
d["M_Ks"] = d.k_m_2mass - 0.078 * d.A0_map.fillna(0) + 5 * np.log10(d.parallax / 100)
d["G"] = d.phot_g_mean_mag - 10; d["lnobs"] = np.log10(d.phot_g_n_obs) - 2.8
d = d[np.isfinite(d[["mh", "M_Ks", "G", "lnobs"]]).all(axis=1) & (d.M_Ks < -3.0)].copy()
d["y"] = d.lsp_dom.astype(float)
for ns in [4, 8, 16, 32]:
    d[f"hp{ns}"] = hp.ang2pix(ns, d.ra.to_numpy(), d.dec.to_numpy(), lonlat=True)
E = np.arange(-9.0, -3.0 + 1e-9, 0.25)
lab = np.unique(np.digitize(d.M_Ks, E), return_inverse=True)[1]
X, names, _ = design(d, ["mh", "G", "lnobs"], bins=lab)
y = d.y.to_numpy()
r = fit_logit(X, y, names)
i = names.index("mh")
b = r.beta[i]
out = {"n": len(d), "n_lsp": int(y.sum()), "beta": b, "se_hessian": float(np.sqrt(r.cov[i, i])),
       "converged": r.converged, "cond_H": r.cond}
for ns in [4, 8, 16, 32]:
    C = robust_cov(X, y, r.beta, d[f"hp{ns}"].to_numpy())
    out[f"se_cluster_hp{ns}"] = float(np.sqrt(C[i, i])); out[f"nclust_hp{ns}"] = int(d[f"hp{ns}"].nunique())


def bfun(idx):
    dd = d.iloc[idx]
    l2 = np.unique(np.digitize(dd.M_Ks, E), return_inverse=True)[1]
    X2, n2, _ = design(dd, ["mh", "G", "lnobs"], bins=l2)
    rr = fit_logit(X2, dd.y.to_numpy(), n2, maxiter=60, tol=1e-7)
    return rr.coef("mh")[0]


for ns in [4, 8]:
    v, f = bootstrap(bfun, d[f"hp{ns}"].to_numpy(), n_boot=200, seed=7)
    out[f"se_blockboot_hp{ns}"] = float(v.std(ddof=1)); out[f"blockboot_fail_hp{ns}"] = f
    out[f"blockboot_hp{ns}_pct"] = [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
# residual spatial correlation: Pearson residuals summed per nside-16 pixel, correlation with neighbours
mu = 1 / (1 + np.exp(-(X @ r.beta)))
res = (y - mu) / np.sqrt(mu * (1 - mu))
pix = d.hp16.to_numpy()
agg = pd.DataFrame({"p": pix, "r": res}).groupby("p").r.agg(["sum", "size"])
agg["z"] = agg["sum"] / np.sqrt(agg["size"])          # ~N(0,1) per pixel if i.i.d.
out["pixel_z_var_nside16"] = float(agg.z.var())        # 1 if i.i.d.; >1 = overdispersion
nb_c = []
for p_, z_ in agg.z.items():
    nb = hp.get_all_neighbours(16, p_); nb = nb[nb >= 0]
    nz = agg.z.reindex(nb).dropna()
    if len(nz):
        nb_c.append((z_, nz.mean()))
nb_c = np.array(nb_c)
out["pixel_z_neighbour_corr_nside16"] = float(np.corrcoef(nb_c[:, 0], nb_c[:, 1])[0, 1])
# sky-pixel fixed effects: beta from within-pixel contrasts only
for ns in [4, 8]:
    pl = pd.factorize(d[f"hp{ns}"])[0]
    D = np.zeros((len(d), pl.max())); D[np.arange(len(d))[pl > 0], pl[pl > 0] - 1] = 1
    Xf = np.column_stack([X, D]); rf = fit_logit(Xf, y, names + [f"p{j}" for j in range(D.shape[1])], maxiter=80, tol=1e-7)
    out[f"beta_within_hp{ns}"] = float(rf.beta[i]); out[f"se_within_hp{ns}"] = float(np.sqrt(rf.cov[i, i]))
    out[f"within_hp{ns}_converged"] = rf.converged
# XP bias: LSP stars read 0.020 dex low (paper Sect. 6) -> shift them up
for delta in [0.01, 0.02, 0.03, 0.04]:
    dd = d.assign(mh=d.mh + delta * d.y)
    X3, n3, _ = design(dd, ["mh", "G", "lnobs"], bins=lab)
    r3 = fit_logit(X3, y, n3)
    out[f"beta_xp_shift_{delta}"] = r3.coef("mh")
json.dump(out, open(f"{pre}_xp_spatial.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
