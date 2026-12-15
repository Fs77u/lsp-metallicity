"""R1 (astrometric excess noise vs predicted orbital wobble) and R2 (NSS orbit size vs
RV-implied size), as registered in docs/preregistration_b2_rv.md.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
W = Path("/home/user/work/rv")
OUT = ROOT / "results" / "stage3_rv"
KM_AU = 1.495978707e8


def alpha_mas(K, P, plx, e=0.0):
    a1 = K * P * 86400 * np.sqrt(1 - e**2) / (2 * np.pi) / KM_AU  # au
    return a1 * plx  # mas (parallax in mas)


def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    cov = np.linalg.inv(X.T @ X) * (r @ r) / (len(y) - X.shape[1])
    return b, np.sqrt(np.diag(cov))


def main():
    s = pd.read_parquet(W / "sample.parquet")
    good = (s.parallax / s.parallax_error > 5) & ~s.ell
    lsp = s[good & s.has_lsp & s.k_lsp.notna()].copy()
    lsp["alpha"] = alpha_mas(lsp.k_lsp, lsp.p_lsp, lsp.parallax)
    lsp["pred"] = 0.36 * lsp.alpha
    rows = []
    for thr in (0.10, 0.05, 0.20):
        t = lsp[lsp.pred >= thr]
        low = (t.astrometric_excess_noise < 0.5 * t.pred).mean() if len(t) else np.nan
        rows.append(dict(test="R1", pred_min_mas=thr, n=len(t), f_low=low,
                         med_eps=t.astrometric_excess_noise.median(), med_pred=t.pred.median(),
                         med_ruwe=t.ruwe.median(), registered=(thr == 0.10)))
    # slope: LSP vs placebo (non-LSP pulsators, K at dominant period)
    pl = s[good & ~s.has_lsp & s.k_dom.notna()].copy()
    pl["alpha"] = alpha_mas(pl.k_dom, pl.p_dom, pl.parallax)
    for name, d in (("LSP", lsp), ("placebo_pulsation", pl)):
        d = d[(d.astrometric_excess_noise > 0) & (d.alpha > 0)]
        X = np.column_stack([np.ones(len(d)), np.log10(d.alpha), d.phot_g_mean_mag - 11, d.bp_rp - 3,
                             np.log10(d.parallax)])
        b, se = ols(np.log10(d.astrometric_excess_noise).to_numpy(), X)
        rows.append(dict(test="R1_slope", sample=name, n=len(d), slope=b[1], se=se[1]))
    # R2
    n = pd.read_parquet(W / "nss_lpv.parquet")
    n.columns = [c.lower() for c in n.columns]
    j = lsp.merge(n, on="source_id")
    j = j[(j.period / j.p_lsp - 1).abs() < 0.1]
    for typ in ("Orbital", "AstroSpectroSB1"):
        t = j[(j.solution_type == typ) & j.inclination.notna() & j.semi_major_axis.notna()]
        e = t.eccentricity.fillna(0).clip(0, 0.95)
        sini = np.abs(np.sin(np.radians(t.inclination)))
        a_spec = alpha_mas(t.k_lsp, t.p_lsp, t.parallax, e) / sini
        ratio = t.semi_major_axis / a_spec
        rows.append(dict(test="R2", sample=typ, n=len(t), ratio_med=ratio.median(),
                         ratio_p16=ratio.quantile(.16), ratio_p84=ratio.quantile(.84),
                         registered=(typ == "Orbital")))
        t.assign(a_spec=a_spec, ratio=ratio).to_csv(OUT / f"r2_{typ}.csv", index=False)
    # all NSS types at P_LSP for context
    j2 = s[s.has_lsp & s.k_lsp.notna() & ~s.ell].merge(n, on="source_id")
    j2["pr"] = j2.period / j2.p_lsp
    ct = pd.crosstab(j2.solution_type, pd.cut(j2.pr, [0, 0.45, 0.55, 0.9, 1.1, 1.9, 2.1, 100]))
    ct.to_csv(OUT / "nss_types_vs_period_ratio.csv")
    print(ct.to_string())
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "r1_r2.csv", index=False)
    print(r.round(3).to_string())
    lsp[["source_id", "k_lsp", "p_lsp", "parallax", "alpha", "pred", "astrometric_excess_noise", "ruwe",
         "phot_g_mean_mag"]].to_csv(OUT / "r1_stars.csv.gz", index=False)


if __name__ == "__main__":
    main()
