"""Independent re-implementation of the LSP / ellipsoidal classification.

Source of the criteria (checked against the paper text, arXiv:2310.06051, Sect. 3.1-3.2):
  Eq. 9  (ELL): A_G < 0.3 mag  and  A_G < 2.5e-3 * A_RV^2      (A in mag, A_RV in km/s)
  Eq. 10 (LSP): A_G < 0.35 mag and  A_G < 1e-7 * P_G^2.5        (P in days)
A_G and A_RV are semi-amplitudes of the fundamental Fourier component.
The FPR authors call Eq. 10 "tentative" and "necessarily approximate"; it was drawn
for the bright FPR (RV) sample, not for the faint DR4 LPV catalogue.

Gaia DR4 publishes model_phot_frequency as an array. The project assumes the order
(f1, 2f1, f2, 2f2, f3, 2f3). ``split_fourier`` does NOT assume this: it identifies
harmonics as entries whose frequency is an integer multiple (2x) of an earlier entry,
and reports rows where the assumed order is violated.
"""
from __future__ import annotations

import numpy as np


def eq10(period, amp):
    p = np.asarray(period, float)
    a = np.asarray(amp, float)
    with np.errstate(invalid="ignore"):
        return np.isfinite(p) & np.isfinite(a) & (a < 0.35) & (a < 1e-7 * p ** 2.5)


def eq9(amp_g, amp_rv):
    a = np.asarray(amp_g, float)
    r = np.asarray(amp_rv, float)
    with np.errstate(invalid="ignore"):
        return np.isfinite(a) & np.isfinite(r) & (a < 0.3) & (a < 2.5e-3 * r ** 2)


def as_array(v):
    """Array column value -> float array. Accepts lists/arrays and the string form '[a b c]'
    that some saved tables use; None/NaN/empty -> empty array."""
    if v is None:
        return np.array([], float)
    if isinstance(v, str):
        s = v.strip().strip("[]").replace(",", " ").split()
        return np.array([float(x) for x in s if x.lower() not in ("--", "nan")], float)
    if np.isscalar(v):
        return np.array([], float) if not np.isfinite(v) else np.array([float(v)])
    return np.asarray(v, float).ravel()


def split_fourier(freqs, amps, rtol=1e-3):
    """Separate fundamentals from harmonics in one star's Fourier model.

    Returns (periods, amplitudes, order_ok) for the fundamentals only.
    order_ok is False if the array is not laid out as (f1, 2f1, f2, 2f2, ...).
    """
    f = as_array(freqs)
    a = as_array(amps)
    m = min(len(f), len(a))
    f, a = f[:m], a[:m]
    is_harm = np.zeros(m, bool)
    for i in range(m):
        for j in range(i):
            if not is_harm[j] and f[j] > 0 and abs(f[i] / f[j] - 2.0) < rtol * 2:
                is_harm[i] = True
                break
    expected = np.zeros(m, bool)
    expected[1::2] = True
    order_ok = bool(np.array_equal(is_harm, expected)) if m % 2 == 0 else False
    fund = ~is_harm & (f > 0)
    return 1.0 / f[fund], a[fund], order_ok


def classify(periods, amps):
    """(lsp_dominant, lsp_any, idx_dominant) for one star's fundamentals."""
    p = np.asarray(periods, float)
    a = np.asarray(amps, float)
    ok = np.isfinite(p) & np.isfinite(a)
    if not ok.any():
        return False, False, -1
    flag = eq10(p, a)
    i = int(np.argmax(np.where(ok, a, -np.inf)))
    return bool(flag[i]), bool(flag.any()), i
