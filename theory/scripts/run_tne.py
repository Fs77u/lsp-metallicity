"""Population run of the thermal non-equilibrium (TNE) cycle model.

  python theory/scripts/run_tne.py [--n 3000]

Writes results/tne_beta_by_lbin.csv and results/tne_noise.csv.
q/S (heating per particle over mass supply) ∝ L^A_QS with wide scatter;
pulsation kicks sigma ∝ L^0.5.  Z here is the abundance of the *free* cooling
molecule former (free O = O-C in O-rich stars, free C = C-O in carbon stars).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent.parent))
from lsptheory import star  # noqa: E402
from lsptheory.tne import classify, simulate  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

R0, A_QS, SCAT, SIG0 = 0.6, 0.3, 0.8, 0.03
LBINS = [("faint M_RP>-2", 150, 344), ("upperRGB -3.8<M_RP<-2", 344, 2400), ("AGB M_RP<-3.8", 2400, 15000)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=3000)
    a = ap.parse_args()
    rng = np.random.default_rng(2)
    n = a.n
    L = 10 ** rng.uniform(np.log10(150), np.log10(15000), n)
    mh = rng.uniform(-2.0, 0.5, n)
    qs = R0 * (L / 1000) ** A_QS * np.exp(SCAT * rng.standard_normal(n))
    sig = SIG0 * (L / 1000) ** 0.5 * np.exp(0.3 * rng.standard_normal(n))
    P = star.p_puls_in_tdyn()
    res = simulate(10 ** mh, qs, 1.0, P, sig, t_total=700, t_burn=100, seed=4)
    lab, ratio, cv = classify(res, P)
    rows = []
    for name, lo, hi in LBINS:
        for mh_lo in (-2.0, -1.0):
            s = (L >= lo) & (L < hi) & (mh >= mh_lo)
            y = (lab[s] == "lsp").astype(float)
            X = np.column_stack([np.ones(s.sum()), mh[s], np.log10(L[s])])
            b, se = logistic_irls(X, y)
            rows.append(dict(lbin=name, mh_min=mh_lo, n=int(s.sum()), frac_lsp=y.mean(), beta_mh=b[1],
                             se_mh=se[1], ratio_median=np.nanmedian(ratio[s & (lab == "lsp")]),
                             cv_median=np.nanmedian(cv[s & (lab == "lsp")])))
    bt = pd.DataFrame(rows)
    out = HERE.parent / "results"
    bt.to_csv(out / "tne_beta_by_lbin.csv", index=False)
    inwin = (lab != "hot") & (lab != "cool")
    nrows = []
    for lo, hi in [(0, 0.03), (0.03, 0.06), (0.06, 0.12), (0.12, 0.3)]:
        s = inwin & (sig >= lo) & (sig < hi)
        nrows.append(dict(sigma_lo=lo, sigma_hi=hi, n=int(s.sum()), frac_coherent=np.mean(lab[s] == "lsp"),
                          cv_median=np.nanmedian(cv[s])))
    nt = pd.DataFrame(nrows)
    nt.to_csv(out / "tne_noise.csv", index=False)
    print(bt.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(nt.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
