"""Independent logistic-regression tools for the audit.

Written from scratch for the audit (it does not import lspml or any project script),
so that the headline numbers are re-derived by different code. Differences from the
project's ``logit_fit`` (scripts/stage4_apogee/03_analysis.py):

* no ridge term by default (the project adds 1e-4 to every slope, including beta);
* convergence, the number of iterations, the Hessian condition number and
  quasi-separation (luminosity bins whose outcome is all 0 or all 1) are reported
  instead of being silently ignored;
* the luminosity bins are built from data-driven edges and empty / degenerate
  bins are merged into their neighbour rather than left in the design matrix;
* sandwich (heteroskedasticity- and cluster-robust) covariances are available;
* bootstrap failures are counted and returned, never dropped silently.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


def _sigmoid(z):
    out = np.empty_like(z, dtype=float)
    pos = z >= 0
    out[pos] = 1.0 / (1.0 + np.exp(-z[pos]))
    ez = np.exp(z[~pos])
    out[~pos] = ez / (1.0 + ez)
    return out


@dataclass
class LogitResult:
    beta: np.ndarray
    cov: np.ndarray
    converged: bool
    n_iter: int
    cond: float
    loglik: float
    names: list = field(default_factory=list)
    n: int = 0
    n_pos: int = 0

    def coef(self, name):
        i = self.names.index(name)
        return float(self.beta[i]), float(np.sqrt(self.cov[i, i]))


def fit_logit(X, y, names=None, weights=None, ridge=0.0, maxiter=200, tol=1e-9):
    """Newton-Raphson logistic regression with diagnostics.

    ridge applies to every column except the first (intercept). weights are
    frequency/sampling weights (used for Horvitz-Thompson style corrections);
    with weights the returned covariance is the robust sandwich, because the
    inverse Hessian is not valid for sampling weights.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    n, k = X.shape
    w0 = np.ones(n) if weights is None else np.asarray(weights, float)
    R = ridge * np.eye(k)
    R[0, 0] = 0.0
    b = np.zeros(k)
    converged = False
    ll_old = -np.inf
    for it in range(1, maxiter + 1):
        mu = _sigmoid(X @ b)
        W = w0 * np.clip(mu * (1 - mu), 1e-15, None)
        H = X.T @ (X * W[:, None]) + R
        g = X.T @ (w0 * (y - mu)) - R @ b
        step = np.linalg.solve(H, g)
        # step halving keeps the log-likelihood monotone
        t = 1.0
        for _ in range(30):
            bn = b + t * step
            z = X @ bn
            ll = np.sum(w0 * (y * z - np.logaddexp(0, z))) - 0.5 * bn @ R @ bn
            if ll >= ll_old - 1e-12:
                break
            t /= 2
        b, ll_old = bn, ll
        if np.max(np.abs(t * step)) < tol:
            converged = True
            break
    mu = _sigmoid(X @ b)
    W = w0 * np.clip(mu * (1 - mu), 1e-15, None)
    H = X.T @ (X * W[:, None]) + R
    Hinv = np.linalg.inv(H)
    if weights is not None:
        S = X * (w0 * (y - mu))[:, None]
        cov = Hinv @ (S.T @ S) @ Hinv
    else:
        cov = Hinv
    ev = np.linalg.eigvalsh(H)
    return LogitResult(b, cov, converged, it, float(ev.max() / max(ev.min(), 1e-300)), float(ll_old),
                       list(names) if names is not None else [f"x{i}" for i in range(k)], n, int(y.sum()))


def robust_cov(X, y, beta, groups=None):
    """Huber-White sandwich; with groups, the cluster-robust (CR1) version."""
    X = np.asarray(X, float)
    mu = _sigmoid(X @ beta)
    Hinv = np.linalg.inv(X.T @ (X * (mu * (1 - mu))[:, None]))
    s = X * (np.asarray(y, float) - mu)[:, None]
    n, k = X.shape
    if groups is None:
        meat = s.T @ s
        adj = n / (n - k)
    else:
        g = np.asarray(groups)
        _, inv = np.unique(g, return_inverse=True)
        G = inv.max() + 1
        sg = np.zeros((G, k))
        np.add.at(sg, inv, s)
        meat = sg.T @ sg
        adj = G / (G - 1) * (n - 1) / (n - k)
    return adj * Hinv @ meat @ Hinv


def lum_bins(v, width=0.25, lo=None, hi=None, min_count=10):
    """Integer bin labels for a luminosity variable.

    Bins of fixed width; bins with fewer than ``min_count`` stars are merged
    into their neighbour towards the centre of the distribution, so that no
    bin is (quasi-)separated by construction. Returns labels 0..m-1.
    """
    v = np.asarray(v, float)
    lo = np.nanmin(v) if lo is None else lo
    hi = np.nanmax(v) if hi is None else hi
    edges = np.arange(lo, hi + width, width)
    lab = np.clip(np.digitize(v, edges) - 1, 0, len(edges) - 2)
    # merge sparse bins
    changed = True
    while changed:
        changed = False
        u, c = np.unique(lab, return_counts=True)
        if len(u) <= 1:
            break
        med = np.median(lab)
        for ui, ci in zip(u, c):
            if ci < min_count:
                others = u[u != ui]
                tgt = others[np.argmin(np.abs(others - ui) + 1e-3 * np.abs(others - med))]
                lab[lab == ui] = tgt
                changed = True
                break
    _, lab = np.unique(lab, return_inverse=True)
    return lab


def design(df, covs, lum=None, bins=None, width=0.25, lo=None, hi=None, min_count=10):
    """Design matrix: intercept, luminosity-bin dummies (reference = first bin), covariates."""
    n = len(df)
    cols = [np.ones(n)]
    names = ["const"]
    if bins is None and lum is not None:
        bins = lum_bins(df[lum].to_numpy(float), width, lo, hi, min_count)
    if bins is not None:
        for j in range(1, int(bins.max()) + 1):
            cols.append((bins == j).astype(float))
            names.append(f"bin{j}")
    for c in covs:
        cols.append(df[c].to_numpy(float))
        names.append(c)
    return np.column_stack(cols), names, bins


def separated_bins(bins, y):
    """Bins in which every star has the same outcome (quasi-separation)."""
    out = []
    for j in np.unique(bins):
        m = bins == j
        if y[m].min() == y[m].max():
            out.append(int(j))
    return out


def bootstrap(fun, groups, n_boot=1000, seed=12345):
    """Resample whole groups with replacement; ``fun(idx)`` returns a scalar or raises.

    Returns (values, n_failed). Failures are counted, not hidden.
    """
    rng = np.random.default_rng(seed)
    g = np.asarray(groups)
    uniq, inv = np.unique(g, return_inverse=True)
    members = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    vals, fails = [], 0
    for _ in range(n_boot):
        pick = rng.integers(0, len(uniq), len(uniq))
        idx = np.concatenate([members[i] for i in pick])
        try:
            v = fun(idx)
            if not np.isfinite(v):
                raise FloatingPointError
            vals.append(v)
        except (np.linalg.LinAlgError, FloatingPointError, ValueError):
            fails += 1
    return np.asarray(vals), fails
