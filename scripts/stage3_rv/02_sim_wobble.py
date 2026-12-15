"""Calibration (before any alpha-vs-epsilon relation is looked at): how much of an
orbital photocentre wobble of semi-major axis alpha survives a 5-parameter
single-star fit as along-scan residual rms, for Gaia DR4-like sampling.

Toy scanning: N transits over T = 2000 d (DR4 ~66 months), times uniform-random,
scan angle uniform-random, parallax factor of a star at random ecliptic latitude.
Circular and e=0.3 orbits, random orientation (isotropic), P in 300..1500 d.
Output r = rms(AL residual)/alpha percentiles per P bin -> results/stage3_rv/sim_wobble.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
rng = np.random.default_rng(1)


def kepler_E(M, e):
    E = M.copy()
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def one(P, e, N=70, T=2000.0):
    t = np.sort(rng.uniform(0, T, N))
    psi = rng.uniform(0, 2 * np.pi, N)
    beta = np.arcsin(rng.uniform(-1, 1))
    lam_s = 2 * np.pi * t / 365.25 + rng.uniform(0, 2 * np.pi)
    # parallax displacement (ecliptic coords, unit parallax)
    px, py = -np.sin(lam_s), -np.cos(lam_s) * np.sin(beta)
    sx, sy = np.sin(psi), np.cos(psi)
    # orbit, unit semi-major axis, isotropic orientation
    inc = np.arccos(rng.uniform(-1, 1)); w = rng.uniform(0, 2 * np.pi); Om = rng.uniform(0, 2 * np.pi)
    M = 2 * np.pi * (t / P + rng.uniform())
    E = kepler_E(M, e)
    X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    A = np.cos(w) * np.cos(Om) - np.sin(w) * np.sin(Om) * np.cos(inc)
    B = np.cos(w) * np.sin(Om) + np.sin(w) * np.cos(Om) * np.cos(inc)
    F = -np.sin(w) * np.cos(Om) - np.cos(w) * np.sin(Om) * np.cos(inc)
    G = -np.sin(w) * np.sin(Om) + np.cos(w) * np.cos(Om) * np.cos(inc)
    dx, dy = B * X + G * Y, A * X + F * Y
    al = dx * sx + dy * sy
    tt = (t - T / 2) / 365.25
    D = np.column_stack([sx, sy, sx * tt, sy * tt, px * sx + py * sy])
    c, *_ = np.linalg.lstsq(D, al, rcond=None)
    return np.sqrt(np.mean((al - D @ c) ** 2))


rows = []
for e in (0.0, 0.3):
    for P in (300, 450, 600, 800, 1000, 1300, 1600):
        r = np.array([one(P, e) for _ in range(3000)])
        rows.append(dict(e=e, P=P, r_p10=np.percentile(r, 10), r_p50=np.median(r), r_p90=np.percentile(r, 90)))
df = pd.DataFrame(rows)
out = ROOT / "results" / "stage3_rv"
out.mkdir(parents=True, exist_ok=True)
df.to_csv(out / "sim_wobble.csv", index=False)
print(df.round(3).to_string())
