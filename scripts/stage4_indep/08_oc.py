"""Stage 4D, part O (descriptive): DR4 LPVs in OCCAM DR17 open clusters.

Members: within the OCCAM radius, PM within 3 sigma of the cluster mean (sigma = PM error (x1.5) + 0.15 mas/yr
internal/systematic), parallax within 3 sigma of the cluster mean parallax (median-like mean of G<17
PM-selected stars, >= 5 stars), RV within 10 km/s when both exist. score_lpv >= 3, ellipsoidals removed.
Output: results/stage4_indep/oc_members.csv
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402

OUT = ROOT / "results" / "stage4_indep"


def main():
    l = pd.read_parquet(ROOT / "data" / "wb" / "oc_lpv.parquet")
    c = pd.read_parquet(ROOT / "data" / "wb" / "oc_plx.parquet")
    d = l.merge(c, on="cluster")
    sp = 0.15
    chi = ((d.pmra - d.PMRA) / np.hypot(1.5 * d.pmra_error, sp)) ** 2 + ((d.pmdec - d.PMDEC) / np.hypot(1.5 * d.pmdec_error, sp)) ** 2
    plx_ok = (d.n >= 5) & (np.abs(d.parallax - d.plx_mean) < 3 * np.hypot(1.5 * d.parallax_error, 0.03))
    rv_ok = ~(np.isfinite(d.radial_velocity) & np.isfinite(d.RV)) | (np.abs(d.radial_velocity - d.RV) < 10)
    m = d[(d.r_arcmin < d.RADIUS) & (chi < 11.8) & plx_ok & rv_ok].copy()
    P, A = g_periods_amplitudes(m)
    f = is_lsp_period(P, A)
    dom = np.argmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
    i = np.arange(len(m))
    m["a_dom"], m["p_dom"], m["lsp_dom"], m["lsp_any"] = A[i, dom], P[i, dom], f[i, dom], f.any(axis=1)
    m["ell"] = is_ellipsoidal(m.a_dom, rv_amplitude(m))
    m["M_RP"] = m.phot_rp_mean_mag + 5 * np.log10(m.plx_mean / 100)
    keep = ["cluster", "source_id", "score_lpv", "FE_H", "FE_H_ERR", "plx_mean", "M_RP", "p_dom", "a_dom", "lsp_dom",
            "lsp_any", "ell", "phot_g_mean_mag", "r_arcmin", "RADIUS"]
    m = m[keep]
    m.to_csv(OUT / "oc_members.csv", index=False)
    s = m[(m.score_lpv >= 3) & ~m.ell]
    print(f"all-score members {len(m)} in {m.cluster.nunique()} clusters; score>=3 non-ell {len(s)} in {s.cluster.nunique()};"
          f" LSP {int(s.lsp_dom.sum())}")
    print(s.sort_values("FE_H").round(2).to_string())


if __name__ == "__main__":
    main()
