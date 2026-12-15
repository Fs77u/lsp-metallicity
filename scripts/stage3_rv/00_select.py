"""Stage 3 RV (B2): build the LSP-RV sample from the shared DR4 LPV+RV table and
pick the subset whose epoch RV / photometry will be downloaded.

Sample rules (fixed before any result was looked at, 2026-12-14):
* LSP period = published photometric period passing Eq. 10 with the largest G
  semi-amplitude (same as P2/P4-P6).
* RV match = an RV-model frequency within 5 % of 1/P_lsp; K = its semi-amplitude.
* ellipsoidal (Eq. 9 on the dominant period) removed.
* Download subset "lsp": matched, n_rv >= 25, K >= 1.5 km/s; top 2000 by K*sqrt(n_rv).
* Calibration subset "mira": dominant period not LSP-like, A_G(dom) > 0.4 mag,
  RV frequency within 5 % of 1/P_dom, n_rv >= 20; top 300 by K*sqrt(n_rv).
Writes /home/user/work/rv/sample.parquet (all matched LSP stars + calibration).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period, is_ellipsoidal  # noqa: E402
from lspml.dr4_columns import _as_matrix  # noqa: E402

SRC = "/mnt/project-files/anomaly-data/lpv_rv.parquet"
OUT = Path("/home/user/work/rv")


def arr(s, w):
    return _as_matrix(s.map(lambda v: np.array(str(v).strip("[]").split(), float)), w)


def main():
    d = pd.read_parquet(SRC)
    F = arr(d.model_phot_frequency, 6)
    names = {}
    for b in "g", "bp", "rp":
        names[b] = arr(d[f"model_{b}_amplitude"], 6)
        names[b + "ph"] = arr(d[f"model_{b}_phase"], 6)
    fr, ar, pr = (arr(d[f"model_rv_{c}"], 8) for c in ("frequency", "amplitude", "phase"))
    r = np.arange(len(d))
    P = 1 / F[:, 0::2]
    A = names["g"][:, 0::2]
    L = is_lsp_period(P, A)
    has = L.any(1)
    k = np.where(L, A, -np.inf).argmax(1)
    dom = np.where(np.isfinite(A), A, -np.inf).argmax(1)
    out = pd.DataFrame({"source_id": d.SOURCE_ID.to_numpy()})
    out["has_lsp"] = has
    out["p_lsp"] = np.where(has, P[r, k], np.nan)
    out["a_lsp"] = np.where(has, A[r, k], np.nan)
    out["p_dom"], out["a_dom"] = P[r, dom], A[r, dom]
    out["lsp_is_dom"] = has & (k == dom)
    for b in "g", "bp", "rp":
        out[f"ph_{b}_lsp"] = np.where(has, names[b + "ph"][:, 0::2][r, k], np.nan)
        out[f"ph_{b}_dom"] = names[b + "ph"][:, 0::2][r, dom]
    # harmonic 2f of LSP in G (index 2k+1)
    out["a_g_lsp_h2"] = np.where(has, names["g"][r, 2 * k + 1], np.nan)
    out["ph_g_lsp_h2"] = np.where(has, names["gph"][r, 2 * k + 1], np.nan)

    def match(per):
        rel = np.abs(fr * per[:, None] - 1)
        rel = np.where(np.isfinite(rel), rel, 9)
        j = rel.argmin(1)
        ok = rel[r, j] < 0.05
        rel2 = np.abs(fr * per[:, None] - 2)
        rel2 = np.where(np.isfinite(rel2), rel2, 9)
        j2 = rel2.argmin(1)
        ok2 = ok & (rel2[r, j2] < 0.1)
        return (np.where(ok, ar[r, j], np.nan), np.where(ok, pr[r, j], np.nan),
                np.where(ok, fr[r, j], np.nan), np.where(ok2, ar[r, j2], np.nan),
                np.where(ok2, pr[r, j2], np.nan))

    out["k_lsp"], out["phrv_lsp"], out["frv_lsp"], out["k2_lsp"], out["phrv2_lsp"] = match(out.p_lsp.to_numpy())
    out["k_dom"], out["phrv_dom"], out["frv_dom"], out["k2_dom"], out["phrv2_dom"] = match(out.p_dom.to_numpy())
    a_rv_first = ar[:, 0]
    out["ell"] = is_ellipsoidal(out.a_dom, a_rv_first)
    keep = ["SOURCE_ID", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "ruwe",
            "astrometric_excess_noise", "astrometric_gof_al", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude",
            "phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error", "num_selected_rv",
            "chemical_type", "score_lpv", "mh", "model_rv_qr5_residuals", "std_dev_rv", "rv_renormalised_gof"]
    out = pd.concat([out, d[keep].reset_index(drop=True)], axis=1)
    out["n_rv"] = out.num_selected_rv
    lsp = out.has_lsp & np.isfinite(out.k_lsp) & ~out.ell
    out["sel_lsp"] = False
    cand = out[lsp & (out.n_rv >= 25) & (out.k_lsp >= 1.5)]
    top = (cand.k_lsp * np.sqrt(cand.n_rv)).sort_values(ascending=False).index[:2000]
    out.loc[top, "sel_lsp"] = True
    mira = (~L[r, dom]) & (out.a_dom > 0.4) & np.isfinite(out.k_dom) & (out.n_rv >= 20)
    cand = out[mira]
    top = (cand.k_dom * np.sqrt(cand.n_rv)).sort_values(ascending=False).index[:300]
    out["sel_mira"] = False
    out.loc[top, "sel_mira"] = True
    OUT.mkdir(parents=True, exist_ok=True)
    out.to_parquet(OUT / "sample.parquet")
    print("LSP matched non-ell", lsp.sum(), "sel_lsp", out.sel_lsp.sum(), "mira cand", mira.sum(), "sel_mira", out.sel_mira.sum())


if __name__ == "__main__":
    main()
