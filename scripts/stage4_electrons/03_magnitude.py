"""P10d: is H- cooling (metal electrons) strong enough, to order of magnitude?

1. Atmosphere side: a_eff = d log(Lambda_H-) / d[M/H] at fixed luminosity
     = s (electron count response to metals)  +  theta * dlogT/d[M/H]
   s, theta from the Saha solver (theory/lsptheory/electrons.py);
   dlogT/d[M/H] at fixed M_Ks measured in the P10 sample.
   Lambda_H- ~ n_H n_e alpha(T): free-bound emission of H-; alpha weakly T dependent.
2. Data side: the onset exponent a that the PR #12 mixed model needs to give the
   observed beta (APOGEE -0.36; XGBoost dust-poor -1.2), using every parameter set
   allowed by the PR #12 fit (dchi2<2.3) and the P10 sample's [Fe/H].
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "theory"))
sys.path.insert(0, str(ROOT / "theory" / "scripts"))
from lsptheory.electrons import electron_budget, DONORS  # noqa: E402
from lsptheory import mixed as mx  # noqa: E402
from run_mixed import logit2  # noqa: E402

OUT = ROOT / "results" / "stage4_electrons"


def atm_side(dlogT):
    rows = []
    for T in (2800, 3000, 3200, 3400):
        for lp in (1.5, 2.5, 3.5):
            h = 0.05
            ne_p = electron_budget(T, lp, {e: h for e in DONORS})[0]
            ne_m = electron_budget(T, lp, {e: -h for e in DONORS})[0]
            s = (np.log10(ne_p) - np.log10(ne_m)) / (2 * h)
            # Lambda ~ n_H n_e alpha(T), n_H ~ P/T at fixed P: d ln Lambda/d ln T = d ln n_e/d ln T - 1
            dT = 0.01
            th = (np.log(electron_budget(T * (1 + dT), lp)[0]) - np.log(electron_budget(T * (1 - dT), lp)[0])) / (2 * dT) - 1
            for dl in dlogT:
                rows.append(dict(T=T, log_pg=lp, s=s, theta=th, dlogT_dMH=dl, a_eff=s + th * dl))
    return pd.DataFrame(rows)


def solve_a(mh, frac, pars, target):
    """Bisection on a (onset exponent) so that the model's beta_det equals target."""
    gamma, q, sig_g, sig_A = pars
    def beta(a):
        rng = np.random.default_rng(7)
        A, _ = mx.population(mh, gamma, a, q, sig_g, sig_A, rng=rng)
        if (A > 0).mean() < frac * 1.02:
            return np.nan
        det = A > np.quantile(A, 1 - frac)
        return logit2(mh, det.astype(float))
    lo, hi = 0.0, 6.0
    b_lo, b_hi = beta(lo), beta(hi)
    if not (np.isfinite(b_lo) and np.isfinite(b_hi)) or not (b_hi <= target <= b_lo):
        return np.nan, b_lo, b_hi
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        bm = beta(mid)
        if not np.isfinite(bm):
            hi = mid; continue
        if bm > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), b_lo, b_hi


def main():
    p = pd.read_parquet(OUT / "p10_sample.parquet")
    # dlogT/d[M/H] at fixed luminosity (0.25 mag bins as fixed effects)
    X = np.column_stack([pd.get_dummies(p.lbin).to_numpy(float), p.FE_H])
    b = np.linalg.lstsq(X, np.log10(p.TEFF), rcond=None)[0]
    dlogT = b[-1]
    print(f"dlogTeff/d[Fe/H] at fixed M_Ks (P10 sample) = {dlogT:+.4f}")
    a = atm_side([dlogT, -0.02, -0.05])
    a.to_csv(OUT / "atm_a_eff.csv", index=False)
    print(a.round(3).to_string())

    g = pd.read_csv(ROOT / "theory/results/mixed_grid_xgboost_dust_poor.csv")
    ok = g[g.chi2 < g.chi2.min() + 2.3]
    pars = ok[["gamma", "q", "sig_g", "sig_A"]].drop_duplicates().to_numpy()
    mh = p.FE_H.to_numpy()
    frac = p.lsp_dom.mean()
    rows = []
    for tgt, tag in [(-0.36, "APOGEE -0.36"), (-0.84, "XGBoost all -0.84"), (-1.21, "XGBoost dust-poor -1.21")]:
        for pr in pars:
            ar, blo, bhi = solve_a(mh, frac, pr, tgt)
            rows.append(dict(target=tag, gamma=pr[0], q=pr[1], sig_g=pr[2], sig_A=pr[3], a_req=ar, beta_a0=blo, beta_a6=bhi))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "a_required.csv", index=False)
    print(r.groupby("target").a_req.describe().round(2))
    print("a=0 gives beta (saturation only):", r.groupby("target").beta_a0.describe()[["min", "50%", "max"]].round(2))


if __name__ == "__main__" and len(sys.argv) == 1:
    main()


def sig_scan():
    """How a_req grows with the star-to-star spread of the drive (sig_g, ln units),
    holding the PR #12 best gamma/q/sig_A."""
    p = pd.read_parquet(OUT / "p10_sample.parquet")
    g = pd.read_csv(ROOT / "theory/results/mixed_grid_xgboost_dust_poor.csv")
    best = g.loc[g.chi2.idxmin()]
    rows = []
    for sg in (0.3, 0.5, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0):
        for q in (0.5, best.q):
            ar, blo, bhi = solve_a(p.FE_H.to_numpy(), p.lsp_dom.mean(), (best.gamma, q, sg, best.sig_A), -0.36)
            rows.append(dict(sig_g=sg, q=q, gamma=best.gamma, a_req_apogee=ar, beta_a0=blo))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "a_required_sigscan.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "scan":
    sig_scan()
