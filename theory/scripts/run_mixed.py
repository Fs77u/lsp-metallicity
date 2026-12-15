"""Fit the mixed model (theory/lsptheory/mixed.py) to the observables of
scripts/stage3_mixed/01_observables.py.

Simulation uses the real [M/H] values of the subset (deconvolved, then noise
sig_mh added back), so the metallicity range and its errors are those of the
data.  The detection floor is set so that the detected fraction equals the
observed one.  Same estimators as the data (beta_det, P2 ladder, P4 gamma*,
amplitude slope above the median), without the photometric covariates.

    python theory/scripts/run_mixed.py [--subset dust_poor] [--mh xgboost]

Writes theory/results/mixed_grid_<mh>_<subset>.csv and mixed_best_<...>.csv
"""
from __future__ import annotations

import argparse
import itertools
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parent
sys.path.insert(0, str(ROOT))
from lsptheory import mixed as mx  # noqa: E402

OUT = ROOT / "results"
GC = np.round(np.arange(0, 3.0001, 0.2), 2)
TARGETS = ["amp_iqr", "beta_det", "beta_q25", "beta_q50", "beta_q75", "gamma_star", "amp_slope_q50"]
SE = {"amp_iqr": "amp_iqr_se", "beta_det": "se_det", "beta_q25": "se_q25", "beta_q50": "se_q50", "beta_q75": "se_q75",
      "gamma_star": "gamma_star_se", "amp_slope_q50": "amp_slope_q50_se"}


def logit2(x, y, n_iter=25):
    """Fast 2-parameter logistic regression, returns slope."""
    X = np.column_stack([np.ones_like(x), x])
    b = np.array([np.log(y.mean() / (1 - y.mean())), 0.0])
    for _ in range(n_iter):
        p = 1 / (1 + np.exp(-X @ b))
        w = p * (1 - p)
        H = X.T @ (X * w[:, None])
        step = np.linalg.solve(H, X.T @ (y - p))
        b += step
        if np.abs(step).max() < 1e-8:
            break
    return b[1]


def model_summary(mh_meas, A, frac):
    d = np.quantile(A, 1 - frac)
    det = A > d
    o = dict(beta_det=logit2(mh_meas, det.astype(float)),
             amp_iqr=float(np.log10(np.percentile(A[det], 75) / np.percentile(A[det], 25))))
    for q in (25, 50, 75):
        c = np.percentile(A[det], q)
        o[f"beta_q{q}"] = logit2(mh_meas, (det & (A > c)).astype(float))
    bs = []
    for gc in GC:
        s = A * 10 ** (gc / 2 * mh_meas)
        c = np.median(s[det])
        bs.append(logit2(mh_meas, (det & (s > c)).astype(float)))
    bs = np.array(bs)
    i = np.where(np.diff(np.sign(bs)) != 0)[0]
    o["gamma_star"] = float(np.interp(0, *((bs[i[0]:i[0] + 2], GC[i[0]:i[0] + 2]) if bs[i[0]] < bs[i[0] + 1]
                                           else (bs[i[0]:i[0] + 2][::-1], GC[i[0]:i[0] + 2][::-1])))) if len(i) else np.nan
    sel = det & (A > np.median(A[det]))
    o["amp_slope_q50"] = float(np.polyfit(mh_meas[sel], np.log10(A[sel]), 1)[0])
    o["frac_oscillating"] = np.nan
    return o


CTX = {}


def run(p):
    gamma, a, q, sig_g, sig_A = p
    mh_t, sig_mh, frac = CTX["mh_t"], CTX["sig_mh"], CTX["frac"]
    rng = np.random.default_rng(7)
    A, osc = mx.population(mh_t, gamma, a, q, sig_g, sig_A, rng=rng)
    mh_m = mh_t + sig_mh * rng.standard_normal(mh_t.size)
    if (A > 0).mean() < frac * 1.02:
        return None
    o = model_summary(mh_m, A, frac)
    o["frac_oscillating"] = osc.mean()
    # metal effect with the onset made metal-blind (q constant): saturation-only share
    A2, _ = mx.population(mh_t, gamma, 0.0, q, sig_g, sig_A, rng=np.random.default_rng(7))
    o["beta_det_satonly"] = logit2(mh_m, (A2 > np.quantile(A2, 1 - frac)).astype(float))
    o.update(gamma=gamma, a=a, q=q, sig_g=sig_g, sig_A=sig_A)
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--subset", default="dust_poor")
    ap.add_argument("--mh", default="xgboost")
    ap.add_argument("--sig_mh", type=float, default=0.12)
    ap.add_argument("--procs", type=int, default=4)
    args = ap.parse_args()
    obs = pd.read_csv(REPO / "results" / "stage3_mixed" / "observables.csv")
    o = obs[(obs.mh == args.mh) & (obs.subset == args.subset)].iloc[0]
    mh = pd.read_csv(REPO / "results" / "stage3_mixed" / f"mh_{args.mh}_{args.subset}.csv")["mh"].to_numpy()
    mh_t = np.tile(mx.deconvolve(mh, args.sig_mh), max(1, 30000 // mh.size))
    CTX.update(mh_t=mh_t, sig_mh=args.sig_mh, frac=o["frac"])
    grid = list(itertools.product(np.round(np.arange(0.0, 1.61, 0.1), 2), [0.0, 0.5, 1.0, 1.5, 2.0, 3.0],
                                  [0.0, 0.3, 0.6, 0.8, 0.9], [0.3, 0.8], [0.2, 0.3, 0.4, 0.5]))
    grid = [g for g in grid if (g[2] == 0.0) == (g[1] == 0.0)]   # q=0: a irrelevant
    with Pool(args.procs, initializer=CTX.update, initargs=(CTX,)) as pool:
        res = [r for r in pool.map(run, grid, chunksize=8) if r is not None]
    r = pd.DataFrame(res)
    chi = 0
    for t in TARGETS:
        chi = chi + ((r[t] - o[t]) / np.hypot(o[SE[t]], 0.03)) ** 2
    r["chi2"] = chi
    r["sat_share"] = r["beta_det_satonly"] / r["beta_det"]
    r = r.sort_values("chi2")
    tag = f"{args.mh}_{args.subset}"
    r.to_csv(OUT / f"mixed_grid_{tag}.csv", index=False)
    best = r.head(15)
    print("observed:", {t: round(o[t], 3) for t in TARGETS})
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(best[["gamma", "a", "q", "sig_g", "sig_A", "chi2", "frac_oscillating", "sat_share"] + TARGETS].round(3))
    # best pure-saturation model for comparison
    ps = r[r.q == 0].head(3)
    print("pure saturation best:")
    print(ps[["gamma", "sig_g", "sig_A", "chi2"] + TARGETS].round(3))
    pd.concat([best.assign(kind="best"), ps.assign(kind="pure_saturation")]).to_csv(
        OUT / f"mixed_best_{tag}.csv", index=False)


if __name__ == "__main__":
    main()
