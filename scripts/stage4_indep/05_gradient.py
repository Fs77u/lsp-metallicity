"""Stage 4D, test R (docs/stage4_indep_prereg.md): Galactic radial metallicity gradient as a spectrum-free
metallicity proxy. g = d[Fe/H]/dR_GC from OCCAM DR17 open clusters (6 < R_GC < 13 kpc, QUAL > 0 preferred),
c_R = d logit P(LSP)/dR_GC for disc LPVs at fixed luminosity; beta_R = c_R / g.

Output: results/stage4_indep/gradient.csv
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "stage4_indep"))
from common import logit_fit, lum_dummies  # noqa: E402

OUT = ROOT / "results" / "stage4_indep"
R0, Z0 = 8.122, 0.0208
AKS_A0 = 0.078


def occam_gradient():
    t = Table.read(ROOT / "data" / "wb" / "occam_cluster-DR17.fits").to_pandas()
    rows = []
    for col in ("R_GC_CG", "R_GC_PARALLAX", "R_GC_DIAS"):
        for qmin in (1, 0):
            d = t[np.isfinite(t[col]) & np.isfinite(t.FE_H) & t[col].between(6, 13) & (t.QUAL >= qmin)]
            w = 1 / np.maximum(d.FE_H_ERR.fillna(0.05), 0.02) ** 2
            A = np.column_stack([np.ones(len(d)), d[col]])
            # unweighted OLS with bootstrap (cluster scatter dominates over formal errors)
            b = np.linalg.lstsq(A, d.FE_H, rcond=None)[0]
            rng = np.random.default_rng(1)
            bs = [np.linalg.lstsq(A[i], d.FE_H.values[i], rcond=None)[0][1]
                  for i in (rng.integers(0, len(d), len(d)) for _ in range(2000))]
            rows.append(dict(rgc=col, qual_min=qmin, n=len(d), g=b[1], g_se=np.std(bs)))
    return pd.DataFrame(rows)


def lpv_table():
    d = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet")
    d = d[(~d.mc) & (~d.bulge) & (~d.ell.astype(bool)) & (d.parallax_over_error > 5)].copy()
    dist = 1.0 / d.parallax  # kpc
    l, b = np.deg2rad(d.l), np.deg2rad(d.b)
    x = R0 - dist * np.cos(b) * np.cos(l)
    y = dist * np.cos(b) * np.sin(l)
    d["R_gc"] = np.hypot(x, y)
    d["z"] = dist * np.sin(b) + Z0
    d["dist_kpc"] = dist
    d["M_Ks"] = d.k_m_2mass - AKS_A0 * d.A0_map.fillna(0) + 5 * np.log10(d.parallax / 100)
    d["G"] = d.phot_g_mean_mag
    d["nobs"] = d.phot_g_n_obs / 100
    return d[np.isfinite(d.M_Ks) & (d.M_Ks < -4.5) & (d.nobs > 0)]


def fit(d, extra, flag="lsp_dom"):
    X, off = lum_dummies(d.M_Ks)
    cols = ["R_gc"] + extra
    X = np.column_stack([X] + [d[c].to_numpy(float) for c in cols])
    b, C = logit_fit(X, d[flag].to_numpy(float))
    return b[off], np.sqrt(C[off, off])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    g = occam_gradient()
    print(g.round(4).to_string())
    gm = g[(g.rgc == "R_GC_CG") & (g.qual_min == 1)].iloc[0]
    d = lpv_table()
    base = d[(d.z.abs() < 0.5) & d.R_gc.between(5, 13)]
    covs = ["G", "nobs", "dist_kpc", "A0_map", "absz"]
    base = base.assign(absz=base.z.abs())
    rows = []
    def add(name, dd, extra=covs, flag="lsp_dom"):
        c, se = fit(dd, extra, flag)
        rows.append(dict(model=name, n=len(dd), n_lsp=int(dd[flag].sum()), c_R=c, c_R_se=se,
                         beta_R=c / gm.g, beta_R_se=abs(se / gm.g)))
    add("R main", base)
    add("R no covariates", base, [])
    add("R lsp_any", base, flag="lsp_any")
    add("R tip band -7.5..-5.5", base[base.M_Ks.between(-7.5, -5.5)])
    add("R |z|<0.2", base[base.absz < 0.2])
    add("R dist<4kpc", base[base.dist_kpc < 4])
    add("R anticentre half (90<l<270)", base[(base.l > 90) & (base.l < 270)])
    add("R centre half", base[(base.l < 90) | (base.l > 270)])
    r = pd.DataFrame(rows)
    r["g_used"] = gm.g
    r["g_se"] = gm.g_se
    r.to_csv(OUT / "gradient.csv", index=False)
    g.to_csv(OUT / "occam_gradient.csv", index=False)
    print(r.round(4).to_string())


if __name__ == "__main__":
    main()
