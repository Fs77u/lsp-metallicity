"""Fit the Hopf/damping model to the LSP fraction and its [M/H] slope only, then
PREDICT the amplitude slope (not used in the fit) and the phase-wander trend.

  python theory/scripts/run_mode.py  -> results/mode_fit.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent.parent))
from lsptheory.mode import population  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

BETA_OBS, FRAC_OBS = -0.88, 0.35   # upper RGB, metallicity-check thread (fraction approximate)
AMP_SLOPE_OBS = -0.34              # d log10 A / d[M/H] among LSP stars (NOT used in the fit)


def stats(gamma, sig_g, g0, adet, n=40000, seed=1, where="growth"):
    rng = np.random.default_rng(seed)
    mh = rng.normal(-0.3, 0.35, n)              # rough metallicity spread of the field sample
    eta, A = population(mh, gamma, sig_g, g0, rng=rng, where=where)
    det = A > adet
    X = np.column_stack([np.ones(n), mh])
    b, _ = logistic_irls(X, det.astype(float))
    m = det
    slope_amp = np.polyfit(mh[m], np.log10(A[m]), 1)[0] if m.sum() > 50 else np.nan
    return det.mean(), b[1], slope_amp


def main():
    rows = []
    for where in ("growth", "saturation"):
     for gamma in (0.5, 1.0, 1.5):
        for sig_g in (0.3, 0.6, 1.0):
            best = None
            for g0 in np.geomspace(0.3, 10, 25):
                for adet in np.geomspace(0.05, 5, 30):
                    f, b, sa = stats(gamma, sig_g, g0, adet, n=8000, where=where)
                    cost = ((f - FRAC_OBS) / 0.05) ** 2 + ((b - BETA_OBS) / 0.1) ** 2
                    if best is None or cost < best[0]:
                        best = (cost, g0, adet)
            _, g0, adet = best
            f, b, sa = stats(gamma, sig_g, g0, adet, where=where)
            rows.append(dict(where=where, gamma=gamma, sig_g=sig_g, g0=g0, a_det=adet, frac=f, beta=b,
                             amp_slope_pred=sa, amp_slope_obs=AMP_SLOPE_OBS, fit_ok=abs(b - BETA_OBS) < 0.15))
    df = pd.DataFrame(rows)
    df.to_csv(HERE.parent / "results" / "mode_fit.csv", index=False)
    print(df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__" and "--p2" not in sys.argv:
    main()


def p2_curve(gamma=1.0, sig_g=0.6, n=60000, seed=3):
    """Pre-registered P2: metallicity slope of the LSP fraction vs amplitude cut.

    The cut is expressed as a quantile of the detected-LSP amplitude
    distribution at the baseline cut, so it maps onto data without knowing the
    amplitude scale."""
    rng = np.random.default_rng(seed)
    mh = rng.normal(-0.3, 0.35, n)
    # baseline fit for this (gamma, sig_g)
    best = None
    for g0 in np.geomspace(0.3, 10, 25):
        for adet in np.geomspace(0.05, 5, 30):
            f, b, _ = stats(gamma, sig_g, g0, adet, n=8000, where="saturation")
            cost = ((f - FRAC_OBS) / 0.05) ** 2 + ((b - BETA_OBS) / 0.1) ** 2
            if best is None or cost < best[0]:
                best = (cost, g0, adet)
    _, g0, adet = best
    _, A = population(mh, gamma, sig_g, g0, rng=rng, where="saturation")
    base = A[A > adet]
    rows = []
    for label, cut in [("half_baseline", 0.5 * adet), ("quarter_baseline", 0.25 * adet), ("baseline", adet)] + \
            [(f"q{int(q*100)}_of_detected", np.quantile(base, q)) for q in (0.25, 0.5, 0.75)]:
        y = (A > cut).astype(float)
        b, se = logistic_irls(np.column_stack([np.ones(n), mh]), y)
        rows.append(dict(cut=label, frac=y.mean(), beta=b[1]))
    return pd.DataFrame(rows)


if __name__ == "__main__" and "--p2" in sys.argv:
    out = pd.concat([p2_curve(1.0, s).assign(sig_g=s) for s in (0.3, 0.6, 1.0)])
    out.to_csv(HERE.parent / "results" / "mode_p2_prediction.csv", index=False)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
