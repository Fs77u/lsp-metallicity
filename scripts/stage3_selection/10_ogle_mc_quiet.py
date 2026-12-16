"""OGLE-III Magellanic Clouds: does the SMC show fewer LSPs only because its stars vary less?

PR #9 found that SMC O-rich giants have about half the pulsation AND LSP
amplitudes of LMC ones at the same M_I, and fewer detected LSPs. PR #13 asked
whether the deficit is just detection: quieter LSPs fall below the noise.

Test ("make the LMC as quiet as the SMC"): in each M_I bin, scale every
detected LMC LSP amplitude by k = median A_puls(SMC) / median A_puls(LMC)
(pulsation amplitudes, independent of the LSP detection), and ask how many of
them the SMC detector would still find:
    expected SMC rate = (1/N_LMC) sum_{det LMC} eff_SMC(k A_i) / eff_LMC(A_i)
with eff(A) = injection-recovery efficiency of the uniform detector in that
galaxy and bin (results/stage3_mc/efficiency.csv, PR #9; linear in log A, 0 at
half the lowest injected amplitude). LMC LSPs that were missed stay missed,
so this is what the SMC would show if it had the LMC's LSP incidence and
only quieter stars. Compared with the observed SMC rate:
    observed/expected ~ 1  -> the deficit is all detection (same incidence);
    observed/expected < 1  -> a real deficit remains.
An earlier attempt to fit a log-normal amplitude distribution with free
incidence was degenerate (incidence -> 1 with most LSPs below the noise),
so the amplitude distribution is not extrapolated here.
Errors: bootstrap over stars (200).

Output: results/stage3_selection/ogle_mc_quiet.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SHARED = Path("/mnt/project-files/stage3_mc")
OUT = ROOT / "results" / "stage3_selection"
OUT.mkdir(parents=True, exist_ok=True)
BINS = [-6.0, -4.6, -4.05, -3.7, -3.4, -3.1, -2.8]
FEH = {"lmc": -0.42, "smc": -0.97}


def eff_fn(E, g, b):
    e = E[(E.galaxy == g) & (E.bin == b)].sort_values("A_inj")
    la = np.r_[np.log10(e.A_inj.iloc[0] / 2), np.log10(e.A_inj.to_numpy())]
    ef = np.r_[0.0, e.eff.to_numpy()]
    return lambda a: np.interp(np.log10(a), la, ef, left=0.0, right=ef[-1])


def load(g):
    D = pd.read_csv(SHARED / f"detect_{g}.csv.gz")
    D = D[(D.sp == "O") & ~D.ell_flag & (D.MI > BINS[0]) & (D.MI <= BINS[-1])].copy()
    D["bin"] = pd.cut(D.MI, BINS).astype(str)
    return D


def main():
    E = pd.read_csv(ROOT / "results" / "stage3_mc" / "efficiency.csv")
    L, S = load("lmc"), load("smc")
    rng = np.random.default_rng(1)
    rows = []
    for b in sorted(L.bin.unique(), key=lambda s: float(s.split(",")[0][1:])):
        l, s = L[L.bin == b], S[S.bin == b]
        k0 = s.A_main.median() / l.A_main.median()
        eL, eS = eff_fn(E, "lmc", b), eff_fn(E, "smc", b)
        Ad = l.A_lsp.where(l.det).to_numpy()
        for kk, tag in ((k0, "k_puls"), (k0 * 0.85, "k_puls-15%"), (k0 * 1.15, "k_puls+15%"), (1.0, "k=1")):
            w = np.where(l.det, eS(kk * np.nan_to_num(Ad, nan=1)) / np.clip(eL(np.nan_to_num(Ad, nan=1)), 0.05, None), 0.0)
            w = np.clip(w, 0, 1.5)
            exp = w.mean()
            obs = s.det.mean()
            bo, be = [], []
            for _ in range(200):
                bo.append(s.det.to_numpy()[rng.integers(0, len(s), len(s))].mean())
                be.append(w[rng.integers(0, len(w), len(w))].mean())
            lr = np.log(np.array(bo) / np.array(be))
            rows.append(dict(bin=b, k=tag, k_value=kk, n_lmc=len(l), n_smc=len(s), rate_lmc=l.det.mean(),
                             rate_smc_obs=obs, rate_smc_expected=exp, obs_over_exp=obs / exp,
                             lo68=np.exp(np.percentile(lr, 16)), hi68=np.exp(np.percentile(lr, 84))))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "ogle_mc_quiet.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(R.round(3))


if __name__ == "__main__":
    main()
