"""Shared selection and the cut-off-period model (pre-registered, docs/preregistration.md)."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

PMIN, PMAX = 1.0, 40.0
TEFF = (5500.0, 6800.0)
ECIRC = 0.05


def strict_gspspec(flags, n=13):
    f = flags.astype(str)
    return f.str.len().ge(n) & f.str[:n].str.fullmatch("0" * n)


def dr4_gspspec_ok(flags, relaxed=False):
    """DR4 GSP-Spec parameter flags (Palicio+2026, arXiv:2612.03724, Table F.4).
    Positions 0-2 (vbroad-induced bias) are never 0 for SB1 binaries (orbital smearing of
    the combined spectrum), so they are not used.  Strict: positions 3-11 all 0.
    Relaxed: positions 3-7 <= 1 and positions 8-11 = 0.  (Deviation 1, docs/deviations.md)"""
    f = flags.astype(str)
    if not relaxed:
        return f.str[3:12].eq("0" * 9)
    return f.str[3:8].str.fullmatch("[01]{5}").fillna(False) & f.str[8:12].eq("0000")


def base_sample(df):
    m = df.solution_type.isin(["SB1", "AstroSpectroSB1", "EclipsingSpectroSB1"])
    m &= df.period.between(PMIN, PMAX)
    for k in ("multi", "trend", "pair1", "pair2"):
        m &= ~df["in_" + k].astype(bool)
    m &= (df.parallax / df.parallax_error) > 5
    m &= (df.semi_amplitude_primary / df.semi_amplitude_primary_error) > 5
    m &= df.eccentricity.notna()
    return df[m].copy()


def with_system(df, system, relaxed=False):
    """Attach teff/logg/mh columns of one metallicity system and apply its cuts."""
    d = df.copy()
    if system == "gspspec":
        d["teff"] = d.teff_gspspec
        d["logg"] = d.logg_gspspec
        d["mh"] = d.mh_gspspec_calib.fillna(d.mh_gspspec)
        ok = dr4_gspspec_ok(d.flags_gspspec, relaxed)
    elif system == "xgboost":
        d["teff"], d["logg"], d["mh"] = d.teff_xgboost, d.logg_xgboost, d.mh_xgboost
        ok = pd.Series(True, index=d.index)
    elif system == "gspphot":
        d["teff"], d["logg"], d["mh"] = d.teff_gspphot, d.logg_gspphot, d.mh_gspphot
        ok = pd.Series(True, index=d.index)
    else:
        raise ValueError(system)
    ok &= d.teff.between(*TEFF) & (d.logg > 3.8) & d.mh.between(-1.5, 0.6)
    d = d[ok].copy()
    d["circ"] = (d.eccentricity < ECIRC).astype(float)
    return d


# ---------------------------------------------------------------- model
NAMES = ["a0", "a1", "a2", "gamma", "lnw", "lc_lo", "lc_hi"]


def lnpc(theta, teff, mh):
    a0, a1, a2, g = theta[:4]
    t = (teff - 6000.0) / 1000.0
    return a0 + a1 * t + a2 * t ** 2 + g * mh


def prob(theta, lnp, teff, mh):
    w = np.exp(theta[4])
    clo, chi = expit(theta[5]), expit(theta[6])
    return clo + (chi - clo) * expit((lnpc(theta, teff, mh) - lnp) / w)


def nll(theta, lnp, teff, mh, y):
    p = np.clip(prob(theta, lnp, teff, mh), 1e-9, 1 - 1e-9)
    return -np.sum(y * np.log(p) + (1 - y) * np.log(1 - p))


THETA0 = np.array([np.log(4.5), -0.8, 0.0, 0.0, np.log(0.15), -2.0, 2.5])


def fit(d, theta0=THETA0, fix_gamma=None):
    lnp, teff, mh, y = np.log(d.period.values), d.teff.values, d.mh.values, d.circ.values
    if fix_gamma is None:
        f = lambda th: nll(th, lnp, teff, mh, y)
        x0 = theta0
    else:
        f = lambda th: nll(np.insert(th, 3, fix_gamma), lnp, teff, mh, y)
        x0 = np.delete(theta0, 3)
    best = None
    for start in (x0, x0 + np.array([0.3] + [0] * (len(x0) - 1)), x0 - np.array([0.3] + [0] * (len(x0) - 1))):
        r = minimize(f, start, method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, xatol=1e-5, fatol=1e-6))
        r = minimize(f, r.x, method="BFGS")
        if best is None or r.fun < best.fun:
            best = r
    th = best.x if fix_gamma is None else np.insert(best.x, 3, fix_gamma)
    return th, best.fun


def bootstrap(d, nboot=200, seed=1):
    rng = np.random.default_rng(seed)
    th0, _ = fit(d)
    out = []
    for _ in range(nboot):
        s = d.iloc[rng.integers(0, len(d), len(d))]
        out.append(fit(s, theta0=th0)[0])
    return th0, np.array(out)
