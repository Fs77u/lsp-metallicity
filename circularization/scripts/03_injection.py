"""Fake gamma from measurement effects only (pre-registered gate).

Uses the real final sample (P, Teff, [M/H], K, N, sigma) but replaces the eccentricities
by a simulation in which the true cut-off period depends on Teff only (Bashi+2023 law,
gamma_true = 0).  Below the cut-off the true orbit is circular; above it e is drawn from
the observed eccentricities of the sample's P > 15 d orbits.  The simulated catalogue is
fitted with the same model; the mean fitted gamma is gamma_fake.
Usage: python 03_injection.py SYSTEM [NREP]
"""
import json, os, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import pandas as pd
import circ
import sim_rv

ROOT = Path(__file__).resolve().parents[1]
NPROC = os.cpu_count()


def _one(a):
    P, k, n, s, et, seed = a
    return sim_rv.simulate(P, k, n, s, et, np.random.default_rng(seed))


def main(system, nrep=10):
    df = pd.read_parquet(ROOT / "data" / "orbits.parquet")
    b = circ.base_sample(df)
    d = circ.with_system(b, system)
    if system == "gspspec" and len(d) < 3000:
        d = circ.with_system(b, system, relaxed=True)
    N = d.rv_n_good_obs_primary.clip(lower=3).values
    K = d.semi_amplitude_primary.values
    sig = d.semi_amplitude_primary_error.values * np.sqrt(N / 2)
    ecc_pool = d.eccentricity[(d.period > 15) & (d.eccentricity >= circ.ECIRC)].values
    pc = 6.5 + (2.5 - 6.5) * (d.teff.values - 5700) / 1100
    pc = np.clip(pc, 1.5, 9)
    rng = np.random.default_rng(7)
    gam, fr = [], []
    for rep in range(nrep):
        e_true = np.where(d.period.values < pc, 0.0, rng.choice(ecc_pool, len(d)))
        seeds = rng.integers(0, 2**31, len(d))
        args = list(zip(d.period.values, K, N, sig, e_true, seeds))
        with Pool(NPROC) as pool:
            e_fit = np.array(pool.map(_one, args, chunksize=200))
        s = d.copy()
        s["circ"] = (e_fit < circ.ECIRC).astype(float)
        th, _ = circ.fit(s)
        gam.append(th[3])
        # misclassification of true-circular orbits vs [M/H]
        tc = e_true == 0
        fr.append(dict(rep=rep, gamma_fake=float(th[3]),
                       false_ecc_rate=float(np.mean(e_fit[tc] >= circ.ECIRC)),
                       false_ecc_rate_metalpoor=float(np.mean(e_fit[tc & (d.mh.values < -0.3)] >= circ.ECIRC)),
                       false_ecc_rate_metalrich=float(np.mean(e_fit[tc & (d.mh.values > 0.1)] >= circ.ECIRC))))
        print(fr[-1], flush=True)
    res = dict(system=system, n=len(d), gamma_fake_mean=float(np.mean(gam)), gamma_fake_sd=float(np.std(gam)), reps=fr)
    (ROOT / "results" / f"injection_{system}.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "reps"}))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 10)
