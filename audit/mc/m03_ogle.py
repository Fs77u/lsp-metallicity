"""MC tension test, step 3 (T2): OGLE-III uniform LSP detector, amplitude-matched SMC/LMC odds ratio.

Pre-registered in audit/mc/PREREGISTRATION.md. Inputs: /mnt/project-files/stage3_mc/detect_*.csv.gz (PR #9),
results/stage3_selection/ogle_mc_quiet.csv (quiet-star correction, PR #20).
O-rich, no ECL/ELL remark, -4.05 < M_I <= -3.1.
T2 : logit(det) ~ M_I bins + log10 A_main + SMC
T2g: outcome = det & A_lsp > A_main (LSP is the largest variation, Gaia-like)
T2d: SMC versus the LMC degraded to SMC noise
T2q: ln(observed/expected) of the quiet-star correction, pooled over the three bins (k = pulsation amplitude ratio, +-15%)
Writes audit/mc/results/m03_ogle.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from auditlib.logit import fit_logit, design  # noqa: E402

SH = Path("/mnt/project-files/stage3_mc")
BINS = [-4.05, -3.7, -3.4, -3.1]


def load(tag):
    D = pd.read_csv(SH / f"detect_{tag}.csv.gz")
    D = D[(D.sp == "O") & ~D.ell_flag & (D.MI > BINS[0]) & (D.MI <= BINS[-1])].copy()
    D["bin"] = np.digitize(D.MI, BINS[1:-1])
    D["la"] = np.log10(D.A_main)
    D["dom"] = (D.det & (D.A_lsp > D.A_main)).astype(float)
    D["detf"] = D.det.astype(float)
    return D


def lnor(L, S, ycol, amp=True):
    d = pd.concat([L.assign(smc=0.0), S.assign(smc=1.0)]).dropna(subset=["la"] if amp else [])
    covs = ["smc", "la"] if amp else ["smc"]
    X, names, _ = design(d, covs, bins=d.bin.to_numpy())
    r = fit_logit(X, d[ycol].to_numpy(float), names)
    b, se = r.coef("smc")
    out = dict(n_lmc=int((d.smc == 0).sum()), n_smc=int(d.smc.sum()), lnOR=b, se=se, OR=float(np.exp(b)), converged=bool(r.converged))
    if amp:
        out["dlogit_dlogA"] = r.coef("la")[0]
    return out


def main():
    L, S, Ld = load("lmc"), load("smc"), load("lmc_degr")
    res = {
        "T2_det_ampmatched": lnor(L, S, "detf"),
        "T2_det_no_amp": lnor(L, S, "detf", amp=False),
        "T2g_dominant_ampmatched": lnor(L, S, "dom"),
        "T2g_dominant_no_amp": lnor(L, S, "dom", amp=False),
        "T2d_det_ampmatched_vs_degraded": lnor(Ld, S, "detf"),
        "T2d_dominant_ampmatched_vs_degraded": lnor(Ld, S, "dom"),
        "median_A_main": {"lmc": float(L.A_main.median()), "smc": float(S.A_main.median())},
    }
    Q = pd.read_csv(ROOT / "results" / "stage3_selection" / "ogle_mc_quiet.csv")
    main_bins = ["(-4.05, -3.7]", "(-3.7, -3.4]", "(-3.4, -3.1]"]
    q = {}
    for k in ("k_puls", "k_puls-15%", "k_puls+15%", "k=1"):
        t = Q[(Q.k == k) & Q.bin.isin(main_bins)]
        obs = (t.n_smc * t.rate_smc_obs).sum()
        exp = (t.n_smc * t.rate_smc_expected).sum()
        # stat error: from per-bin 68% intervals, combined in quadrature with n_smc weights
        sl = 0.5 * (np.log(t.hi68) - np.log(t.lo68))
        w = (t.n_smc * t.rate_smc_expected) / exp
        q[k] = dict(obs_over_exp=float(obs / exp), ln=float(np.log(obs / exp)), se_stat=float(np.sqrt(((w * sl) ** 2).sum())))
    q["se_sys_k15"] = 0.5 * abs(q["k_puls-15%"]["ln"] - q["k_puls+15%"]["ln"])
    res["T2q_quiet"] = q
    (HERE / "results").mkdir(exist_ok=True)
    json.dump(res, open(HERE / "results" / "m03_ogle.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
