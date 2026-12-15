"""Shared helpers for stage 4D (same logistic model as scripts/stage4_apogee/03_analysis.py)."""
import numpy as np


def logit_fit(X, y, ridge=1e-4, w=None):
    X = np.asarray(X, float); y = np.asarray(y, float)
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    b = np.zeros(X.shape[1])
    R = ridge * np.eye(X.shape[1]); R[0, 0] = 0
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        v = np.clip(mu * (1 - mu), 1e-12, None) * w
        H = X.T @ (X * v[:, None]) + R
        st = np.linalg.solve(H, X.T @ (w * (y - mu)) - R @ b)
        b += st
        if np.abs(st).max() < 1e-10:
            break
    mu = 1 / (1 + np.exp(-(X @ b)))
    H = X.T @ (X * (mu * (1 - mu) * w)[:, None]) + R
    return b, np.linalg.inv(H)


def lum_dummies(mag, lo=-9.0, hi=-4.5, step=0.25):
    """Intercept + one dummy per 0.25 mag luminosity bin (PR #19 design). Returns (X, n_cols)."""
    mag = np.asarray(mag, float)
    edges = np.arange(lo, hi + 1e-9, step)
    k = np.clip(np.digitize(mag, edges), 0, len(edges))
    cats = sorted(set(k))
    cols = [np.ones(len(mag))] + [(k == c).astype(float) for c in cats[1:]]
    return np.column_stack(cols), len(cols)
