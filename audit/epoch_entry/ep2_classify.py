"""Classify every light curve with the pre-registered algorithm (PREREGISTRATION.md).
Usage: python ep2_classify.py LCDIR OUT.parquet [NPROC]"""
import sys, glob
from multiprocessing import Pool
import numpy as np, pandas as pd
from astropy.timeseries import LombScargle
FMIN, FMAX, DF = 0.00034, 0.03, 1.7e-5
FREQ = np.arange(FMIN, FMAX + DF / 2, DF)

def design(t, freqs):
    cols = [np.ones_like(t)]
    for f in freqs:
        cols += [np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)]
    return np.vstack(cols).T

def wfit(t, y, w, freqs):
    X = design(t, freqs); sw = np.sqrt(w)
    c, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    return c, X @ c

def prewhiten(t, m, e, kmax=3, fap_lim=1e-3):
    w = 1 / e ** 2; freqs = []; faps = []
    res = m - np.average(m, weights=w)
    for _ in range(kmax):
        ls = LombScargle(t, res, e)
        p = ls.power(FREQ, method="cython" if False else "fast", assume_regular_frequency=True)
        k = int(np.argmax(p)); fap = float(ls.false_alarm_probability(p[k], method="baluev", minimum_frequency=FMIN, maximum_frequency=FMAX))
        if not fap < fap_lim:
            break
        freqs.append(FREQ[k]); faps.append(fap)
        c, model = wfit(t, m, w, freqs); res = m - model
    if freqs:
        c, _ = wfit(t, m, w, freqs)
        amps = [float(np.hypot(c[1 + 2 * i], c[2 + 2 * i])) for i in range(len(freqs))]
    else:
        amps = []
    return freqs, amps, faps

def one(sid, d):
    d = d[np.isfinite(d.g_obs_time) & np.isfinite(d.g_flux) & (d.g_flux > 0) & np.isfinite(d.g_flux_error) & (d.g_flux_error > 0)]
    t = d.g_obs_time.to_numpy(float); m = -2.5 * np.log10(d.g_flux.to_numpy(float)); e = 1.0857 * d.g_flux_error.to_numpy(float) / d.g_flux.to_numpy(float)
    e = np.clip(e, 1e-3, None)  # floor 1 mmag
    n0 = len(t)
    if n0 < 20:
        return dict(source_id=sid, n_ep=n0, n_used=n0, ok=False)
    fr, am, fa = prewhiten(t, m, e)
    # one 5-sigma (MAD) clipping iteration around the first fit, then refit
    model = wfit(t, m, 1 / e ** 2, fr)[1] if fr else np.full_like(m, np.average(m, weights=1 / e ** 2))
    r = m - model; mad = 1.4826 * np.median(np.abs(r - np.median(r)))
    keep = np.abs(r - np.median(r)) < 5 * mad if mad > 0 else np.ones_like(r, bool)
    t, m, e = t[keep], m[keep], e[keep]
    if len(t) < 20:
        return dict(source_id=sid, n_ep=n0, n_used=len(t), ok=False)
    fr, am, fa = prewhiten(t, m, e)
    out = dict(source_id=sid, n_ep=n0, n_used=len(t), ok=True, gmag=float(25.6874 + np.median(m)), nfreq=len(fr), rms=float(np.std(m)), base=float(t.max() - t.min()))
    for i in range(3):
        out[f"P{i+1}"] = 1 / fr[i] if i < len(fr) else np.nan
        out[f"A{i+1}"] = am[i] if i < len(fr) else np.nan
        out[f"fap{i+1}"] = fa[i] if i < len(fr) else np.nan
    return out

def work(f):
    d = pd.read_parquet(f); rows = []
    for sid, dd in d.groupby("source_id"):
        try:
            rows.append(one(int(sid), dd))
        except Exception as ex:  # noqa: BLE001
            rows.append(dict(source_id=int(sid), ok=False, err=repr(ex)[:100]))
    return rows

if __name__ == "__main__":
    files = sorted(glob.glob(sys.argv[1] + "/b*.parquet")); npr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    with Pool(npr) as p:
        rows = [r for rr in p.map(work, files) for r in rr]
    pd.DataFrame(rows).to_parquet(sys.argv[2]); print(len(rows))
