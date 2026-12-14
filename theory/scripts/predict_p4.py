"""Pre-registered prediction P4 (2026-12-14): metallicity-SCALED amplitude threshold.

Saturation model (lsptheory/mode.py, where='saturation'): the occurrence of the
LSP mode (eta > 0) does not depend on Z; only the saturated amplitude does,
A = sqrt(eta) * Z^(-gamma/2).  So if an LSP is counted only when
A * 10^(+gamma/2 [M/H]) > c, i.e. the threshold follows the predicted amplitude
scaling, the [M/H] slope beta of the LSP fraction must vanish.

This script gives the expected beta in the data set-up, including scatter in the
measured [M/H] (XGBoost error ~0.1-0.2 dex), and the same number for the
growth-rate model (metals damp the linear growth), which is the alternative.

  python theory/scripts/predict_p4.py -> theory/results/p4_prediction.csv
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

FIT = pd.read_csv(HERE.parent / "results" / "mode_fit.csv")


def run(where, gamma_true, sig_g, gamma_cut, mh_err, n=80000, seed=7):
    row = FIT[(FIT["where"] == where) & np.isclose(FIT["gamma"], gamma_true) & np.isclose(FIT["sig_g"], sig_g)]
    g0, adet = float(row["g0"].iloc[0]), float(row["a_det"].iloc[0])
    rng = np.random.default_rng(seed)
    mh = rng.normal(-0.3, 0.35, n)
    _, A = population(mh, gamma_true, sig_g, g0, rng=rng, where=where)
    mh_obs = mh + mh_err * rng.standard_normal(n)
    det = A > adet
    # reference cut c = median detected amplitude at [M/H]=0 equivalent
    c = np.median((A * 10 ** (gamma_cut / 2 * mh))[det])
    y = det & (A * 10 ** (gamma_cut / 2 * mh_obs) > c)
    b, se = logistic_irls(np.column_stack([np.ones(n), mh_obs]), y.astype(float))
    return b[1]


def main():
    rows = []
    for where, gts in (("saturation", (0.5, 1.0, 1.5)), ("growth", (1.0,))):
        for gt in gts:
            for sg in (0.3, 0.6, 1.0):
                for gc in (0.8, 1.0):
                    for err in (0.0, 0.15):
                        rows.append(dict(model=where, gamma_true=gt, sig_g=sg, gamma_cut=gc,
                                         mh_err=err, beta=run(where, gt, sg, gc, err)))
    out = pd.DataFrame(rows)
    out.to_csv(HERE.parent / "results" / "p4_prediction.csv", index=False)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
