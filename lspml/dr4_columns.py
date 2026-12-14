"""Map DR4-LPV catalogue columns to (periods, amplitudes) arrays.

The DR4-LPV catalogue publishes Fourier models with up to three fundamental
periods, each with its first harmonic, so the G model has 2, 4 or 6
frequencies ordered as fundamental / harmonic pairs (arXiv:2612.06074,
Sect. 2.3 and App. B). The exact column layout is checked against
results/schema/ (written by scripts/00_discover_schema.py); the resolver below
accepts the two layouts the archive has used before and fails loudly
otherwise, listing the columns it saw.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

NMAX = 3


def _as_matrix(series: pd.Series, width: int) -> np.ndarray:
    out = np.full((len(series), width), np.nan)
    for i, v in enumerate(series.to_numpy()):
        if v is None or (np.isscalar(v) and not np.isfinite(v)):
            continue
        arr = np.asarray(v, dtype=float).ravel()[:width]
        out[i, : len(arr)] = arr
    return out


def _find(cols, *patterns):
    for p in patterns:
        rx = re.compile(p, re.I)
        hits = [c for c in cols if rx.fullmatch(c)]
        if hits:
            return hits
    return []


def g_periods_amplitudes(df: pd.DataFrame):
    """Return (P, A): arrays (n, 3) of fundamental periods [d] and G semi-amplitudes [mag]."""
    cols = list(df.columns)

    # Layout 1 (actual DR4 layout, checked 2026-12-14): array columns
    # model_phot_frequency (shared by G/BP/RP) and model_g_amplitude, ordered
    # (f1, 2f1, f2, 2f2, f3, 2f3).
    fcol = _find(cols, r"model_phot_frequency", r"model_g_freq\w*", r"g_freq\w*", r"frequencies_g")
    acol = _find(cols, r"model_g_ampl\w*", r"g_ampl\w*", r"amplitudes_g")
    if fcol and acol:
        F = _as_matrix(df[fcol[0]], 2 * NMAX)[:, 0::2]   # fundamentals
        A = _as_matrix(df[acol[0]], 2 * NMAX)[:, 0::2]
        with np.errstate(divide="ignore"):
            P = np.where(F > 0, 1.0 / F, np.nan)
        return P, A

    # Layout 2: scalar columns per period, e.g. frequency1 / amplitude_g1
    fs = [_find(cols, rf"frequency_?{k}", rf"freq_?{k}", rf"period_?{k}")
          for k in range(1, NMAX + 1)]
    As = [_find(cols, rf"amplitude_g_?{k}", rf"g_amplitude_?{k}", rf"amplitude_?{k}")
          for k in range(1, NMAX + 1)]
    if fs[0] and As[0]:
        P = np.full((len(df), NMAX), np.nan)
        A = np.full((len(df), NMAX), np.nan)
        for k in range(NMAX):
            if not (fs[k] and As[k]):
                continue
            v = df[fs[k][0]].to_numpy(dtype=float)
            P[:, k] = v if fs[k][0].lower().startswith("period") else 1.0 / v
            A[:, k] = df[As[k][0]].to_numpy(dtype=float)
        return P, A

    raise KeyError("No period/amplitude columns recognised in DR4-LPV table. "
                   f"Columns seen: {cols}")


def rv_amplitude(df: pd.DataFrame) -> np.ndarray:
    """First RV semi-amplitude [km/s] where an RV model exists, else NaN."""
    cols = list(df.columns)
    acol = _find(cols, r"model_rv_ampl\w*", r"rv_ampl\w*", r"amplitude_rv_?1?")
    if not acol:
        return np.full(len(df), np.nan)
    return _as_matrix(df[acol[0]], 1)[:, 0]
