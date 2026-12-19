"""Injection-recovery: how often does a Gaia-like RV orbit fit call a circular orbit
eccentric (and vice versa), given each star's number of RV epochs and RV precision?

For each real star we keep P, N (rv_n_good_obs_primary), K and the per-epoch RV error
sigma = sigma_K * sqrt(N/2) (circular-fit relation).  Epoch times are drawn uniformly
over the 66-month DR4 baseline (approximation to the scanning law).  We fit circular and
eccentric Keplerians at the known period (grid in e and periastron phase, linear in
gamma/K cos w/K sin w), keep the eccentric solution only if an F test (Lucy & Sweeney
1971, 5% level, as in the DR4 SB1 pipeline) prefers it, and classify e<0.05 as circular.
"""
import numpy as np

BASE = 66 * 30.44
EG = np.linspace(0.0, 0.8, 33)[1:]
PH = np.linspace(0, 1, 24, endpoint=False)


def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def true_anom(M, e):
    E = kepler_E(M, e)
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def ls_rss(X, y, w):
    # weighted least squares residual sum of squares for a stack of design matrices X[...,N,k]
    Xw = X * w[..., None]
    A = np.einsum("...nk,...nl->...kl", Xw, X)
    b = np.einsum("...nk,...n->...k", Xw, y)
    beta = np.linalg.solve(A + 1e-12 * np.eye(A.shape[-1]), b[..., None])[..., 0]
    r = y - np.einsum("...nk,...k->...n", X, beta)
    return np.sum(w * r ** 2, axis=-1)


def fit_star(t, y, sig, P):
    w = 1 / sig ** 2
    ph = 2 * np.pi * t / P
    Xc = np.stack([np.ones_like(t), np.cos(ph), np.sin(ph)], -1)
    rss_c = ls_rss(Xc, y, w)
    # eccentric grid
    M = 2 * np.pi * (t[None, None, :] / P - PH[None, :, None])
    e = EG[:, None, None]
    v = true_anom(M, e)
    Xe = np.stack([np.ones_like(v), np.cos(v) + e, np.sin(v)], -1)
    rss = ls_rss(Xe, np.broadcast_to(y, v.shape), np.broadcast_to(w, v.shape))
    i = np.unravel_index(np.argmin(rss), rss.shape)
    rss_e, e_best = rss[i], EG[i[0]]
    N = len(t)
    if N <= 6:
        return 0.0
    F = ((rss_c - rss_e) / 2) / (rss_e / (N - 5))
    from scipy.stats import f as fdist
    p = fdist.sf(F, 2, N - 5)
    return e_best if p < 0.05 else 0.0


def simulate(P, K, N, sig, e_true, rng):
    t = np.sort(rng.uniform(0, BASE, int(N)))
    w0 = rng.uniform(0, 2 * np.pi)
    M = 2 * np.pi * (t / P - rng.uniform())
    v = true_anom(M, e_true) if e_true > 0 else M
    y = K * (np.cos(v + w0) + e_true * np.cos(w0)) + rng.normal(0, sig, len(t))
    return fit_star(t, y, np.full(len(t), sig), P)
