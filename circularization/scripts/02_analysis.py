"""Main analysis following docs/preregistration.md (frozen functions in circ.py).
Order: sample sizes -> bootstrap sigma(gamma) and gamma_fake (stop conditions) -> gamma.
Usage: python 02_analysis.py   (after 01_fetch_gaia.py and 03_injection.py for both systems)
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
import circ

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def fit_cov(d, covs, theta0):
    """Robustness: ln Pcut gets extra linear terms in standardized covariates."""
    Z = np.column_stack([(d[c] - d[c].mean()) / d[c].std() for c in covs])
    lnp, teff, mh, y = np.log(d.period.values), d.teff.values, d.mh.values, d.circ.values

    def f(th):
        base, b = th[:7], th[7:]
        w = np.exp(base[4]); clo, chi = expit(base[5]), expit(base[6])
        lpc = circ.lnpc(base, teff, mh) + Z @ b
        p = np.clip(clo + (chi - clo) * expit((lpc - lnp) / w), 1e-9, 1 - 1e-9)
        return -np.sum(y * np.log(p) + (1 - y) * np.log(1 - p))
    r = minimize(f, np.concatenate([theta0, np.zeros(len(covs))]), method="Nelder-Mead",
                 options=dict(maxiter=40000, maxfev=40000))
    r = minimize(f, r.x, method="BFGS")
    return r.x


def boot_gamma(d, nboot, theta0, fn=None, seed=3):
    rng = np.random.default_rng(seed)
    g = []
    for _ in range(nboot):
        s = d.iloc[rng.integers(0, len(d), len(d))]
        g.append(fn(s)[3] if fn else circ.fit(s, theta0=theta0)[0][3])
    return float(np.std(g)), g


def main():
    df = pd.read_parquet(ROOT / "data" / "orbits.parquet")
    for c in df.columns:
        if c not in ("solution_type", "flags_gspspec", "flags", "bit_index") and df[c].dtype != bool:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    base = circ.base_sample(df)
    out = {"n_fetched": len(df), "n_base": len(base)}
    samples = {}
    for sysname in ("gspspec", "xgboost", "gspphot"):
        d = circ.with_system(base, sysname)
        if sysname == "gspspec" and len(d) < 3000:
            d = circ.with_system(base, sysname, relaxed=True)
            out["gspspec_relaxed_flags"] = True
        samples[sysname] = d
        out[f"n_{sysname}"] = len(d)
    print("sample sizes", out, flush=True)

    res = {}
    for sysname, d in samples.items():
        th0, bt = circ.bootstrap(d, nboot=200)
        sig = float(np.std(bt[:, 3]))
        inj = RES / f"injection_{sysname}.json"
        gf = json.loads(inj.read_text())["gamma_fake_mean"] if inj.exists() else np.nan
        print(f"[{sysname}] N={len(d)} sigma(gamma)={sig:.4f} gamma_fake={gf:+.4f}", flush=True)
        r = dict(n=len(d), sigma_gamma=sig, gamma_fake=gf,
                 theta=dict(zip(circ.NAMES, map(float, th0))),
                 gamma=float(th0[3]), gamma_corr=float(th0[3] - (gf if gf == gf else 0)),
                 ci95=[float(np.percentile(bt[:, 3], 2.5) - (gf if gf == gf else 0)),
                       float(np.percentile(bt[:, 3], 97.5) - (gf if gf == gf else 0))],
                 circ_frac=float(d.circ.mean()))
        # robustness (pre-registered, section 5)
        rob = {}
        dd = d.assign(vt=4.74 * np.hypot(d.pmra, d.pmdec) / d.parallax, dist=1000 / d.parallax,
                      lmf=np.log10(d.mass_function.clip(lower=1e-6)))
        if sysname == "gspspec":
            thin = dd[dd.alphafe_gspspec_calib.fillna(dd.alphafe_gspspec) < 0.1]
        else:
            thin = dd[dd.vt < 50]
        for name, s in [("thin_disc", thin), ("ruwe_lt_1.4", dd[dd.ruwe < 1.4]), ("volume_plx_gt_2", dd[dd.parallax > 2])]:
            if len(s) > 300:
                sg, _ = boot_gamma(s, 50, th0)
                rob[name] = dict(n=len(s), gamma=float(circ.fit(s, theta0=th0)[0][3]), sigma=sg)
        for name, covs in [("cov_massfunction", ["lmf"]), ("cov_G_dist", ["phot_g_mean_mag", "dist"])]:
            s = dd.dropna(subset=covs)
            g = float(fit_cov(s, covs, th0)[3])
            rob[name] = dict(n=len(s), gamma=g)
        r["robustness"] = rob
        res[sysname] = r
        print(json.dumps(r, indent=1), flush=True)
    out["results"] = res
    (RES / "main_result.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
