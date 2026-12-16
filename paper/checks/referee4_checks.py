"""Checks for the Gemini web re-review (2026-12-16 06:20 UTC).
1. APOGEE worst case combining a step offset D0 for LSP stars, a centred log-amplitude slope,
   and a non-parametric (binned) amplitude bias.
2. Bulge (DR4 LPVs flagged bulge, fixed distance 8.2 kpc): d[M/H]/dlog A_LSP among LSP stars,
   and d[M/H]/dlog A_dom among non-LSP stars, at fixed apparent K.
Run: python paper/checks/referee4_checks.py APOGEE_PARQUET STAGE3_STARS_PARQUET
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from referee_checks import fit  # noqa: E402
OUT = Path(__file__).resolve().parent
rows = []


def beta(d, col):
    dd, r = fit(d, [col], "lsp_dom", "MKs_plx", -9.0, -4.5, 0.25)
    return r[col]


s = pd.read_parquet(sys.argv[1])
q = (~s.mc) & (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
    & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
carbon = ((s.C_FE - s.O_FE) > 0.2).fillna(False)
p = s[q & ~carbon & (s.parallax_over_error > 5) & (s.MKs_plx < -4.5)].copy()
p["lA"] = np.where(p.lsp_dom == 1, np.log10(p.amp_lsp), np.log10(p.a_dom))
p = p[np.isfinite(p.lA)].copy(); p["FE_H"] = p.FE_H.astype(float); p["mh_xgboost"] = p.mh_xgboost.astype(float)
lsp = (p.lsp_dom == 1).to_numpy()
# measured slopes at fixed M_K (bins) for LSP and non-LSP
def slope(d):
    X = np.column_stack([np.ones(len(d)), d.lA, d.MKs_plx])
    b, *_ = np.linalg.lstsq(X, d.FE_H, rcond=None)
    return b[1]
sL, sN = slope(p[lsp]), slope(p[~lsp])
print(f"APOGEE slopes: LSP {sL:+.3f}, non-LSP {sN:+.3f}; n={len(p)}")
# non-parametric: subtract binned median FE_H(lA) relative to the lowest-amplitude quintile, per group
def binned(d):
    qs = pd.qcut(d.lA, 5, labels=False)
    med = d.groupby(qs).FE_H.median()
    return d.FE_H - (med[qs].to_numpy() - med.iloc[0])
for D0 in [0.0, 0.01, 0.02, 0.03, 0.04]:
    for mode in ["none", "linear-centred", "binned"]:
        fe = p.FE_H.copy()
        if mode == "linear-centred":
            fe[lsp] = p.FE_H[lsp] - sL * (p.lA[lsp] - p.lA[lsp].median())
            fe[~lsp] = p.FE_H[~lsp] - sN * (p.lA[~lsp] - p.lA[~lsp].median())
        elif mode == "binned":
            fe[lsp] = binned(p[lsp]); fe[~lsp] = binned(p[~lsp])
        fe = fe + D0 * p.lsp_dom
        b, e = beta(p.assign(fe=fe), "fe")
        rows.append({"test": f"APOGEE D0={D0} amp={mode}", "n": len(p), "beta": b, "se": e})
        print(f"D0={D0:.2f} {mode:15s} beta={b:+.3f}±{e:.3f} ({b/e:+.1f} sigma)")
# bulge
w = pd.read_parquet(sys.argv[2])
w = w[w.bulge.astype(bool) & (~w.ell.astype(bool)) & np.isfinite(w.mh_xgboost) & np.isfinite(w.k_m_2mass)].copy()
w["K0"] = w.k_m_2mass - 0.11 * w.A0_map.fillna(0)
w["MK"] = w.K0 - 14.57
w = w[w.MK.between(-8, -5)].copy(); w["mh_xgboost"] = w.mh_xgboost.astype(float)
for grp, d, acol in [("bulge LSP", w[w.lsp_dom == 1], "amp_lsp"), ("bulge non-LSP", w[w.lsp_dom == 0], "a_dom")]:
    d = d[np.isfinite(np.log10(d[acol]))]
    X = np.column_stack([np.ones(len(d)), np.log10(d[acol]), d.MK])
    y = d.mh_xgboost.to_numpy()
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * r.var())
    rows.append({"test": f"{grp} d[M/H]/dlogA", "n": len(d), "beta": b[1], "se": se[1]})
    print(f"{grp}: n={len(d)} d[M/H]/dlogA = {b[1]:+.3f}±{se[1]:.3f}")
    Xr = np.column_stack([np.ones(len(d)), y, d.MK])
    br, *_ = np.linalg.lstsq(Xr, np.log10(d[acol]), rcond=None)
    print(f"   reverse dlogA/d[M/H] = {br[1]:+.3f}")
pd.DataFrame(rows).to_csv(OUT / "referee4_checks.csv", index=False)
