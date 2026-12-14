"""Uniform LSP detector for OGLE-III I-band light curves (stage 3, Magellanic Cloud comparison).

The catalogue's "LSP" remark is a by-eye / semi-automatic flag whose sensitivity depends on the
star's apparent brightness, so LMC and SMC flags are not directly comparable. Here every light
curve, LMC or SMC, is put through the same automatic procedure, and the detection efficiency is
measured by injecting synthetic LSP signals into real light curves (inject_lsp + detect).

Procedure (detect):
  1. quadratic trend + iterative prewhitening: Lomb-Scargle on the residuals, take the highest
     peak, refit all sinusoids + trend jointly (linear least squares), up to K frequencies;
  2. amplitude S/N of each frequency = semi-amplitude / mean residual amplitude spectrum within
     +-df_noise of the frequency (local noise, so red noise at low frequency is accounted for);
  3. LSP = a frequency with S/N >= snr_min whose period lies in the sequence-D band supplied by
     the caller (galaxy-specific ridge in log P vs M_I, +-half-width in dex), excluding the
     1-yr / half-yr windows in EXCLUDE.
Returns the D-band frequency with the largest amplitude (if any), its amplitude and S/N.
"""
from __future__ import annotations

import numpy as np
from astropy.timeseries import LombScargle

FMIN, FMAX = 1 / 3000.0, 1 / 8.0
# periods excluded from the D band: 1-yr and 1/2-yr systematics of ground-based photometry
# (spike at 350-375 d in a first SMC run, see docs/stage3_mc_report.md)
EXCLUDE = [(340.0, 395.0), (176.0, 190.0)]


def _design(t, freqs, t0):
    x = (t - t0) / 1000.0
    X = [np.ones_like(t), x, x * x]
    for f in freqs:
        X += [np.cos(2 * np.pi * f * t), np.sin(2 * np.pi * f * t)]
    return np.array(X).T


def clean(t, m, e, nmad=6.0):
    """Drop points with absurd errors and >nmad MAD outliers from a running-median-free robust fit."""
    ok = np.isfinite(m) & np.isfinite(t) & (e < 0.2)
    t, m, e = t[ok], m[ok], e[ok]
    med = np.median(m)
    mad = 1.4826 * np.median(np.abs(m - med)) + 1e-4
    ok = np.abs(m - med) < max(nmad * mad, 0.5)
    return t[ok], m[ok], e[ok]


def prewhiten(t, m, K=5, oversample=10):
    t0 = t.mean()
    T = t.max() - t.min()
    fgrid = np.arange(FMIN, FMAX, 1.0 / (oversample * T))
    freqs = []
    resid = m - np.polyval(np.polyfit((t - t0) / 1000, m, 2), (t - t0) / 1000)
    coef = None
    for _ in range(K):
        p = LombScargle(t, resid, fit_mean=True, center_data=True).power(fgrid, method="fast")
        # forbid re-picking (near) an already chosen frequency
        for f in freqs:
            p[np.abs(fgrid - f) < 1.5 / T] = 0
        freqs.append(fgrid[np.argmax(p)])
        X = _design(t, freqs, t0)
        coef, *_ = np.linalg.lstsq(X, m, rcond=None)
        resid = m - X @ coef
    amps = np.hypot(coef[3::2], coef[4::2])
    return np.array(freqs), amps, resid, fgrid


def local_noise(t, resid, freqs, df_noise=0.002):
    """Mean residual semi-amplitude spectrum within +-df_noise of each frequency."""
    N = len(t)
    out = []
    for f in freqs:
        g = np.linspace(max(FMIN / 2, f - df_noise), f + df_noise, 200)
        P = LombScargle(t, resid, fit_mean=True, center_data=True, normalization="psd").power(g)
        out.append(np.mean(np.sqrt(4 * P / N)))
    return np.array(out)


def detect(t, m, e, dband, K=5, snr_min=4.0):
    """dband = (Pmin, Pmax) in days. Returns dict with the best D-band signal (or None fields)."""
    t, m, e = clean(t, m, e)
    if len(t) < 50:
        return dict(n=len(t), P_lsp=np.nan, A_lsp=np.nan, snr_lsp=np.nan, det=False,
                    P_main=np.nan, A_main=np.nan, rms_res=np.nan)
    freqs, amps, resid, _ = prewhiten(t, m, K=K)
    noise = local_noise(t, resid, freqs)
    snr = amps / noise
    P = 1 / freqs
    inD = (P >= dband[0]) & (P <= dband[1])
    for a, b in EXCLUDE:
        inD &= ~((P >= a) & (P <= b))
    # main (pulsation) signal = largest-amplitude frequency shorter than the D band
    sh = P < dband[0]
    j = np.argmax(np.where(sh, amps, -1)) if sh.any() else None
    res = dict(n=len(t), rms_res=float(np.std(resid)),
               P_main=float(P[j]) if j is not None else np.nan,
               A_main=float(amps[j]) if j is not None else np.nan)
    cand = inD & (snr >= snr_min)
    if cand.any():
        i = np.argmax(np.where(cand, amps, -1))
        res.update(P_lsp=float(P[i]), A_lsp=float(amps[i]), snr_lsp=float(snr[i]), det=True)
    else:
        # report the strongest D-band frequency anyway (sub-threshold), for diagnostics
        if inD.any():
            i = np.argmax(np.where(inD, amps, -1))
            res.update(P_lsp=float(P[i]), A_lsp=float(amps[i]), snr_lsp=float(snr[i]), det=False)
        else:
            res.update(P_lsp=np.nan, A_lsp=np.nan, snr_lsp=np.nan, det=False)
    return res


def inject_lsp(t, m, P, A, rng):
    """Add a sinusoid of semi-amplitude A (mag) and period P (d) with random phase."""
    ph = rng.uniform(0, 2 * np.pi)
    return m + A * np.sin(2 * np.pi * t / P + ph)
