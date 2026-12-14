"""Stage 2 / ratio: can the refit method of 13_refit_all.py see a real integer lock?

For 400 random LMC N=7-9 stars: keep time stamps; inject the star's fitted LSP (k<=2) + a pulsation
at exactly N*f_L (locked) or at a random ratio (unlocked), with the fitted pulsation amplitude,
phase diffusion tau = 500 d (matches the observed seasonal coherence) and the fitted residual noise.
Start the refit from catalogue-like values perturbed by the typical catalogue-vs-refit difference.
Output: results/stage2_ratio/refit_injection.csv (recovered fraction |phi| < 0.03)
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).parent))
OUT = ROOT / "results" / "stage2_ratio"
LC = ROOT / "data" / "ogle3" / "lmc" / "photI"
basis = __import__("13_refit_all").basis
TAU = 500.0


def refit(t, y, fL0, fp0):
    t0 = t.mean()

    def chi(p):
        if abs(p[0]) > 0.02 or abs(p[1]) > 0.02:
            return 1e9
        X = basis(t, fL0 * (1 + p[0]), fp0 * (1 + p[1]), None, t0)
        c, *_ = np.linalg.lstsq(X, y, rcond=None)
        return ((y - X @ c) ** 2).sum()
    p0 = min([(0.0, q) for q in np.linspace(-0.015, 0.015, 31)], key=chi)
    r = minimize(chi, p0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-10, maxiter=400))
    return fp0 * (1 + r.x[1]) / (fL0 * (1 + r.x[0]))


def main():
    rng = np.random.default_rng(7)
    T = pd.read_csv(OUT / "ogle3_lmc_ratios.csv")
    T = T[T.N.between(7, 9)].drop_duplicates("id").sample(400, random_state=4)
    rows = []
    for _, s in T.iterrows():
        f = LC / f"{s.id}.dat"
        if not f.exists():
            continue
        d = np.loadtxt(f, ndmin=2)
        t, m = d[:, 0], d[:, 1]
        t0 = t.mean()
        fL = 1 / s.PL
        X = basis(t, fL, 1 / s.Pp, None, t0)
        c, *_ = np.linalg.lstsq(X, m, rcond=None)
        lsp = X[:, :7] @ c[:7]
        ap = np.hypot(c[7], c[8])
        sig = (m - X @ c).std()
        dt = np.diff(t, prepend=t[0])
        for mode in ("locked", "unlocked"):
            rtrue = s.N if mode == "locked" else s.N + rng.uniform(-0.5, 0.5)
            ph = np.cumsum(rng.normal(0, np.sqrt(2 * dt / TAU)))
            y = lsp + ap * np.cos(2 * np.pi * rtrue * fL * t + ph + rng.uniform(0, 6.3)) + rng.normal(0, sig, len(t))
            # start values perturbed like real catalogue periods (~0.4 % each)
            fL0 = fL * (1 + rng.normal(0, 0.004)); fp0 = rtrue * fL * (1 + rng.normal(0, 0.004))
            r = refit(t, y, fL0, fp0)
            rows.append(dict(id=s.id, mode=mode, rtrue=rtrue, rfit=r))
    R = pd.DataFrame(rows)
    R["phi"] = R.rfit - np.round(R.rfit)
    R.to_csv(OUT / "refit_injection.csv", index=False)
    for mode, G in R.groupby("mode"):
        print(mode, len(G), "frac |phi|<0.03: %.3f  <0.06: %.3f  median|rfit-rtrue| %.3f" % (
            (G.phi.abs() < 0.03).mean(), (G.phi.abs() < 0.06).mean(), np.median(abs(G.rfit - G.rtrue))))


if __name__ == "__main__":
    main()
