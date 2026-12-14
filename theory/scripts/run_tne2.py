"""Two-stage TNE model (hydrogen trigger + metal-line brake) population run.

  python theory/scripts/run_tne2.py   -> results/tne2_by_mh.csv, results/tne2_beta_by_lbin.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent.parent))
from lsptheory import star  # noqa: E402
from lsptheory.tne import classify, simulate, two_stage  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

R0, SCAT, SIG0 = 100.0, 0.5, 0.01
LBINS = [("faint M_RP>-2", 150, 344), ("upperRGB -3.8<M_RP<-2", 344, 2400), ("AGB M_RP<-3.8", 2400, 15000)]


def main(n=2400):
    rng = np.random.default_rng(2)
    L = 10 ** rng.uniform(np.log10(150), np.log10(15000), n)
    mh = rng.uniform(-3.0, 0.5, n)
    qs = R0 * (L / 1000) ** 0.3 * np.exp(SCAT * rng.standard_normal(n))
    sig = SIG0 * (L / 1000) ** 0.5 * np.exp(0.3 * rng.standard_normal(n))
    P = star.p_puls_in_tdyn()
    res = simulate(10 ** mh, qs, 1.0, P, sig, p=two_stage(), t_total=600, t_burn=100, seed=4)
    lab, ratio, cv = classify(res, P)
    amp = np.log(res.N_max / res.N_min)
    rows = []
    for e in np.arange(-3.0, 0.5, 0.5):
        s = (mh >= e) & (mh < e + 0.5)
        m = s & (lab == "lsp")
        rows.append(dict(mh_lo=e, n=int(s.sum()), frac_lsp=np.mean(lab[s] == "lsp"),
                         frac_hot=np.mean(lab[s] == "hot"), frac_cool=np.mean(lab[s] == "cool"),
                         frac_erratic=np.mean(lab[s] == "erratic"),
                         ratio_median=np.nanmedian(ratio[m]) if m.any() else np.nan,
                         cv_median=np.nanmedian(cv[m]) if m.any() else np.nan,
                         lnN_amp_median=np.median(amp[m]) if m.any() else np.nan))
    by = pd.DataFrame(rows)
    brow = []
    for name, lo, hi in LBINS:
        s = (L >= lo) & (L < hi) & (mh > -1)
        y = (lab[s] == "lsp").astype(float)
        X = np.column_stack([np.ones(s.sum()), mh[s], np.log10(L[s])])
        b, se = logistic_irls(X, y)
        brow.append(dict(lbin=name, n=int(s.sum()), frac_lsp=y.mean(), beta_mh=b[1], se_mh=se[1]))
    bt = pd.DataFrame(brow)
    out = HERE.parent / "results"
    by.to_csv(out / "tne2_by_mh.csv", index=False)
    bt.to_csv(out / "tne2_beta_by_lbin.csv", index=False)
    print(by.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(bt.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
