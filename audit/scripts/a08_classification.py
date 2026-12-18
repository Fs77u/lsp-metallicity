"""Audit: sensitivity of beta to the LSP definition (APOGEE sample and Gaia XP wide sample).

The project labels a star 'LSP' when its DOMINANT period satisfies Eq. 10 of the Gaia FPR paper
(A < 0.35 mag and A < 1e-7 P^2.5), a line its authors call tentative. For P >~ 400 d every A < 0.35 mag
qualifies, so long-period fundamental-mode pulsators (Mira-like / SRa) of modest amplitude can be counted as
LSPs. Variants: (i) threshold scaled x0.5 / x2; (ii) dominant period must lie >= 0.25 dex above the O-rich
Mira (fundamental) P-L relation in K (Whitelock+2008: M_K = -3.51 (log P - 2.38) - 7.25), i.e. in the
sequence-D region; (iii) any-period definition.
Usage: python a08_classification.py APOGEE_TABLE STAGE3_STARS KINEMATICS OUT_PREFIX
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402


def logP_C(mk):
    return 2.38 + (mk + 7.25) / -3.51


def variants(dd, mkcol):
    lp = np.log10(dd.p_dom)
    a = dd.a_dom
    v = {"paper: dominant period, Eq.10": dd.lsp_dom.astype(bool)}
    for f in [0.3, 0.5, 0.7, 1.5, 2.0, 3.0]:
        v[f"Eq.10 threshold x{f}"] = (a < 0.35) & (a < f * 1e-7 * dd.p_dom ** 2.5)
    v["Eq.10 AND logP_dom > logP_Mira(M_K)+0.25"] = dd.lsp_dom.astype(bool) & (lp > logP_C(dd[mkcol]) + 0.25)
    v["Eq.10 AND logP_dom > logP_Mira(M_K)+0.40"] = dd.lsp_dom.astype(bool) & (lp > logP_C(dd[mkcol]) + 0.40)
    v["any period, Eq.10"] = dd.lsp_any.astype(bool)
    return v


out = {}
# APOGEE
s = pd.read_parquet(sys.argv[1])
if "score_lpv" in s:
    s = s[s.score_lpv >= 3]
d = base_cuts(s)
E = np.arange(-9.0, -4.5 + 1e-9, 0.25)
lab = np.unique(np.digitize(d.MKs, E), return_inverse=True)[1]
res = {}
for k, yv in variants(d, "MKs").items():
    X, n, _ = design(d, ["FE_H"], bins=lab)
    r = fit_logit(X, yv.to_numpy(float), n)
    res[k] = {"frac": float(yv.mean()), "beta": r.coef("FE_H")[0], "se": r.coef("FE_H")[1]}
# how many 'LSP' dominant periods sit within 0.25 dex of the Mira relation, vs [Fe/H]
l = d[d.lsp_dom.astype(bool)]
near = np.log10(l.p_dom) < logP_C(l.MKs) + 0.25
res["share of LSP stars with P_dom < P_Mira+0.25dex"] = float(near.mean())
res["  same, [Fe/H]<-0.5 / >=-0.5"] = [float(near[l.FE_H < -0.5].mean()), float(near[l.FE_H >= -0.5].mean())]
out["apogee"] = res
# XP wide sample (same construction as a06)
w = pd.read_parquet(sys.argv[2]); k = pd.read_parquet(sys.argv[3])
w = w.merge(k[["source_id", "radial_velocity"]], on="source_id", how="left")
w = w[~w.ell.astype(bool) & ~w.bulge.astype(bool) & (w.parallax_over_error > 5) & np.isfinite(w.radial_velocity)].copy()
w["mh"] = w.mh_xgboost.astype(float)
w["M_Ks"] = w.k_m_2mass - 0.078 * w.A0_map.fillna(0) + 5 * np.log10(w.parallax / 100)
w["G"] = w.phot_g_mean_mag - 10; w["lnobs"] = np.log10(w.phot_g_n_obs) - 2.8
w = w[np.isfinite(w[["mh", "M_Ks", "G", "lnobs", "p_dom", "a_dom"]]).all(axis=1) & (w.M_Ks < -3.0)].copy()
labw = np.unique(np.digitize(w.M_Ks, np.arange(-9.0, -3.0 + 1e-9, 0.25)), return_inverse=True)[1]
resw = {"n": len(w)}
for kk, yv in variants(w, "M_Ks").items():
    X, n, _ = design(w, ["mh", "G", "lnobs"], bins=labw)
    r = fit_logit(X, yv.to_numpy(float), n, maxiter=100, tol=1e-8)
    resw[kk] = {"frac": float(yv.mean()), "beta": r.coef("mh")[0], "se": r.coef("mh")[1]}
out["xp_wide"] = resw
json.dump(out, open(f"{sys.argv[4]}_classification.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
