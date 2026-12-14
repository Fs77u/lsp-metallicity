"""LSP / ellipsoidal / pulsation criteria and photometric helpers.

All functions are vectorised over numpy arrays so they can be applied to
whole catalogues. References:

* Eq. 9 and Eq. 10 of Gaia Collaboration, Trabucchi et al. (2023),
  "Gaia FPR: Radial velocity time series of long-period variables",
  arXiv:2310.06051.
* Gaia DR4 LPV catalogue, Mowlavi et al. (2026), arXiv:2612.06074: the
  criteria are applied to the *dominant* period (largest G semi-amplitude),
  and W_GRP = M_GRP - 1.3 (G_BP - G_RP).
"""
from __future__ import annotations

import numpy as np


def is_ellipsoidal(a_g, a_rv):
    """Eq. 9: ELL candidate if A_G < 0.3 mag and A_G < 2.5e-3 * A_RV^2.

    a_g  : G-band semi-amplitude [mag]
    a_rv : RV semi-amplitude [km/s]; NaN where no RV model -> False.
    """
    a_g = np.asarray(a_g, dtype=float)
    a_rv = np.asarray(a_rv, dtype=float)
    with np.errstate(invalid="ignore"):
        return (a_g < 0.3) & (a_g < 2.5e-3 * a_rv**2)


def is_lsp_period(period_d, a_g):
    """Eq. 10: LSP-like if A_G < 0.35 mag and A_G < 1e-7 * P^2.5.

    Applies to one (period, G semi-amplitude) pair. NaN inputs -> False.
    """
    p = np.asarray(period_d, dtype=float)
    a = np.asarray(a_g, dtype=float)
    with np.errstate(invalid="ignore"):
        return (a < 0.35) & (a < 1e-7 * p**2.5)


def dominant_index(amplitudes):
    """Index of the largest semi-amplitude along the last axis (NaN-safe).

    amplitudes : array (n_star, n_period). Rows that are all-NaN return -1.
    """
    amp = np.asarray(amplitudes, dtype=float)
    allnan = np.all(~np.isfinite(amp), axis=-1)
    filled = np.where(np.isfinite(amp), amp, -np.inf)
    idx = np.argmax(filled, axis=-1)
    return np.where(allnan, -1, idx)


def lsp_flags(periods, amplitudes):
    """Two LSP flags per star from up to N published photometric periods.

    Returns (lsp_dominant, lsp_any):
      lsp_dominant : Eq. 10 holds for the dominant period (DR4 paper choice).
      lsp_any      : Eq. 10 holds for at least one published period
                     (more inclusive; catches LSPs that are not dominant).
    """
    P = np.asarray(periods, dtype=float)
    A = np.asarray(amplitudes, dtype=float)
    per_period = is_lsp_period(P, A)
    lsp_any = np.any(per_period, axis=-1)
    idx = dominant_index(A)
    rows = np.arange(P.shape[0])
    safe = np.clip(idx, 0, P.shape[-1] - 1)
    lsp_dom = per_period[rows, safe] & (idx >= 0)
    return lsp_dom, lsp_any


def abs_mag(m, parallax_mas):
    """Absolute magnitude from apparent magnitude and parallax [mas]."""
    plx = np.asarray(parallax_mas, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.asarray(m, dtype=float) + 5.0 * np.log10(plx / 1000.0) + 5.0


def wesenheit_grp(m_grp_abs, bp, rp):
    """Gaia Wesenheit W_GRP = M_GRP - 1.3 (G_BP - G_RP)."""
    return np.asarray(m_grp_abs) - 1.3 * (np.asarray(bp) - np.asarray(rp))
