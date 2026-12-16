"""Emulator of the Gaia DR4 LPV period search, for injection-recovery tests.

Follows Mowlavi et al. (2026, arXiv:2612.06074), Sect. 2.3 and Appendix B:

* each of G, G_RP, G_BP is searched independently (>= 20 epochs) with a
  least-squares (generalised Lomb-Scargle) periodogram over 0.00034-0.03 1/d,
  step 1.7e-5 1/d;
* up to 3 frequencies are extracted by pre-whitening, each kept only if its
  Baluev (2008) false-alarm probability is < 0.01; the peak is refined and the
  model (fundamental + first harmonic per period) is refitted after each step;
* periods are reconciled across bands with Eq. B.1 (accumulated phase
  difference < 0.5 cycle), kept only if found in >= 2 bands, ordered by the
  number of bands (G, RP, BP precedence) then extraction order, at most 3;
* the common set (f and 2f each) is fitted to G; a model is "published" only
  if the first period is > 35 d.

Not emulated (documented in docs/stage3_selection_report.md): the free-frequency
non-linear refit, the F-test on harmonics, the amplitude/phase-error and
scan-angle publication criteria, and the upstream classification step.

The LSP flag of the main analysis is then Eq. 10 of arXiv:2310.06051 applied to
the dominant (largest G semi-amplitude) period, as in lspml.criteria.
"""
from __future__ import annotations

import numpy as np
from astropy.timeseries import LombScargle

FMIN, FMAX, DF = 0.00034, 0.03, 1.7e-5
FGRID = np.arange(FMIN, FMAX + DF / 2, DF)
FAP_MAX = 0.01
BANDS = ("g", "rp", "bp")


def _design(t, freqs, harm=True):
    cols = [np.ones_like(t)]
    for f in freqs:
        for k in ((1, 2) if harm else (1,)):
            w = 2 * np.pi * k * f * t
            cols += [np.cos(w), np.sin(w)]
    return np.column_stack(cols)


def fit_fourier(t, y, freqs, w=None):
    """Weighted linear fit of constant + (f, 2f) per frequency.
    Returns (coef, resid, semi-amplitudes of the fundamentals)."""
    X = _design(t, freqs)
    if w is None:
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    else:
        sw = np.sqrt(w)
        coef, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    resid = y - X @ coef
    amps = np.array([np.hypot(coef[1 + 4 * i], coef[2 + 4 * i]) for i in range(len(freqs))])
    return coef, resid, amps


def search_band(t, y, dy, nmax=3):
    """Pre-whitening search in one band. Returns list of extracted frequencies."""
    if len(t) < 20:
        return []
    T = t.max() - t.min()
    freqs = []
    resid = y - np.average(y, weights=1 / dy**2)
    w = 1 / dy**2
    for _ in range(nmax):
        ls = LombScargle(t, resid, dy, fit_mean=True, center_data=True)
        p = ls.power(FGRID)
        for f in freqs:                      # do not re-pick an extracted peak
            p[np.abs(FGRID - f) < 1.0 / T] = 0
        i = int(np.argmax(p))
        fap = ls.false_alarm_probability(p[i], method="baluev",
                                         minimum_frequency=FMIN, maximum_frequency=FMAX)
        if not fap < FAP_MAX:
            break
        # refine around the peak
        fine = np.linspace(FGRID[i] - DF, FGRID[i] + DF, 41)
        fine = fine[fine > 0]
        f0 = fine[int(np.argmax(ls.power(fine)))]
        freqs.append(f0)
        _, resid, _ = fit_fourier(t, y, freqs, w)
    return freqs


def periods_match(p1, p2, T1, T2):
    """Eq. B.1."""
    d = abs(p1 - p2)
    return max(d / p1 * T1 / p1, d / p2 * T2 / p2) < 0.5


def reconcile(found, T):
    """found: dict band -> list of freqs (extraction order); T: band -> duration.
    Returns list of (period, nbands) ordered as in DR4, at most 3."""
    cands = []          # (period, set of bands, (band rank, extraction index))
    for bi, b in enumerate(BANDS):
        for k, f in enumerate(found.get(b, [])):
            P = 1.0 / f
            for c in cands:
                if b not in c[1] and any(periods_match(P, Pc, T[b], T[bc]) for bc, Pc in c[3].items()):
                    c[1].add(b)
                    c[3][b] = P
                    break
            else:
                cands.append([P, {b}, (bi, k), {b: P}])
    keep = [c for c in cands if len(c[1]) >= 2]
    keep.sort(key=lambda c: (-len(c[1]), c[2]))
    out = []
    for c in keep[:3]:
        P = c[3].get("g", c[0])
        out.append((P, len(c[1]), "".join(b[0] for b in BANDS if b in c[1])))
    return out


def run_pipeline(lc):
    """lc: dict band -> (t, mag, err). Returns dict with the published-model emulation."""
    found, T = {}, {}
    for b in BANDS:
        if b not in lc:
            continue
        t, y, dy = lc[b]
        T[b] = t.max() - t.min() if len(t) > 1 else 1.0
        found[b] = search_band(t, y, dy)
    common = reconcile(found, T)
    res = dict(n_found={b: len(found.get(b, [])) for b in BANDS}, periods=[], amps=[],
               published=False, score3=False)
    if not common or common[0][0] <= 35:
        return res
    t, y, dy = lc["g"]
    P = np.array([c[0] for c in common])
    _, _, A = fit_fourier(t, y, 1.0 / P, 1 / dy**2)
    res.update(periods=P, amps=A, published=True,
               score3=any(c[1] == 3 for c in common), nbands=[c[1] for c in common])
    return res


def lsp_dominant(res):
    """Eq. 10 on the dominant period. Returns (flag, P_dom, A_dom)."""
    if not res["published"]:
        return False, np.nan, np.nan
    i = int(np.argmax(res["amps"]))
    P, A = res["periods"][i], res["amps"][i]
    return bool((A < 0.35) and (A < 1e-7 * P**2.5)), P, A


# --------------------------------------------------------------------------
# semi-synthetic light curves


def ou_process(t, tau, sigma, rng):
    """Ornstein-Uhlenbeck (damped random walk) sampled at sorted times t."""
    x = np.empty(len(t))
    x[0] = rng.normal(0, sigma)
    for i in range(1, len(t)):
        a = np.exp(-(t[i] - t[i - 1]) / tau)
        x[i] = a * x[i - 1] + rng.normal(0, sigma * np.sqrt(1 - a * a))
    return x


def fourier_model(t, freqs, amps, phases, tref):
    y = np.zeros_like(t)
    for f, a, p in zip(freqs, amps, phases):
        if np.isfinite(f) and np.isfinite(a) and np.isfinite(p):
            y += a * np.cos(2 * np.pi * f * (t - tref) + p)
    return y
