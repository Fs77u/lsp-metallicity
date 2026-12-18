"""Audit: collider / sample-selection test using ALL APOGEE bright giants, not only DR4 LPVs.

The headline sample is conditioned on being a DR4 LPV (score_lpv>=3). If entry into the LPV catalogue
depends on both metallicity (e.g. through pulsation amplitude) and on having an LSP (an LSP adds
variability), conditioning on catalogue membership can bias beta (collider bias).
Universe here: APOGEE giants with the same spectroscopic cuts and the project's colour pre-selection
(J-K>0.8 or Teff<=4300), EDR3 parallax/error>5 and M_K(EDR3)<-4.5. DR4 LPV membership and the LSP flag are
taken from the project's APOGEE x DR4 table (built from exactly this pre-selection); non-members count as
'not an LPV'. A small fraction of non-members may be DR4 LPVs whose source_id changed from EDR3.
Usage: python a09_collider.py APOGEE_SLIM.parquet PROJECT_TABLE.parquet OUT_PREFIX
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402

a = pd.read_parquet(sys.argv[1]); p = pd.read_parquet(sys.argv[2]); pre = sys.argv[3]
a = a[(a.GAIAEDR3_SOURCE_ID > 0) & ((a.EXTRATARG.fillna(0).astype(int) & 16) == 0)]
a = a.sort_values("SNR", ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
q = (a.SNR >= 70) & ((a.ASPCAPFLAG.fillna(0).astype(np.int64) & (1 << 23)) == 0) & a.TEFF.between(3200, 4500) \
    & (a.LOGG < 2.0) & np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0) & ~((a.C_FE - a.O_FE) > 0.2).fillna(False) \
    & (((a.J - a.K) > 0.8) | a.TEFF.between(1, 4300))
ra, dec = np.radians(a.RA), np.radians(a.DEC)
def sep(r0, d0):
    r0, d0 = np.radians(r0), np.radians(d0)
    return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
q &= ~((sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7))
u = a[q].copy()
with np.errstate(invalid="ignore", divide="ignore"):
    u["MK"] = u.K - u.AK_TARG.clip(lower=0) + 5 * np.log10(u.GAIAEDR3_PARALLAX / 100)
u = u[(u.GAIAEDR3_PARALLAX / u.GAIAEDR3_PARALLAX_ERROR > 5) & (u.MK < -4.5)]
m = p[["GAIAEDR3_SOURCE_ID", "lsp_dom", "lsp_any", "ell"]].drop_duplicates("GAIAEDR3_SOURCE_ID")
u = u.merge(m, on="GAIAEDR3_SOURCE_ID", how="left")
u["lpv"] = u.lsp_dom.notna()
u = u[~(u.ell.fillna(False).astype(bool))]           # drop catalogue ellipsoidals from everything
u["lsp"] = u.lsp_dom.fillna(False).astype(float)
u["lspany"] = u.lsp_any.fillna(False).astype(float)
u["nonlsp_lpv"] = (u.lpv & (u.lsp == 0)).astype(float)
E = np.arange(-9.0, -4.5 + 1e-9, 0.25)
lab = np.unique(np.digitize(u.MK, E), return_inverse=True)[1]
X, names, _ = design(u, ["FE_H"], bins=lab)
out = {"n_universe": len(u), "n_lpv": int(u.lpv.sum()), "frac_lpv": float(u.lpv.mean())}
for yname, lab_ in [("lpv", "P(DR4 LPV | giant)"), ("lsp", "P(LSP-dominant LPV | giant)  [collider-free]"),
                    ("lspany", "P(any-period LSP LPV | giant)"), ("nonlsp_lpv", "P(non-LSP LPV | giant)")]:
    r = fit_logit(X, u[yname].to_numpy(float), names)
    out[lab_] = r.coef("FE_H")
lp = u[u.lpv]
Xl, nl, _ = design(lp, ["FE_H"], bins=np.unique(np.digitize(lp.MK, E), return_inverse=True)[1])
out["P(LSP | LPV) [paper estimand, EDR3 parallax]"] = fit_logit(Xl, lp.lsp.to_numpy(), nl).coef("FE_H")
json.dump(out, open(f"{pre}_collider.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
