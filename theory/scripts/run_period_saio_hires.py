"""Higher-resolution re-check of the Saio-prescription OCM (delicate, resolution-sensitive).

    python theory/scripts/run_period_saio_hires.py  -> results/ocm_saio_hires.csv
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from lsptheory import envelope as en, oscill as osc  # noqa: E402
from run_period_problem import BASE, VARIANTS, teff_lmc  # noqa: E402


def one(task):
    name, logL = task
    q = dict(BASE, **VARIANTS[name])
    p = en.EnvParams(M=q["M"], L=10 ** logL, alpha=q["alpha"], Z=q["Z"])
    env = en.model_at(p, teff_lmc(logL) * 10 ** q["dlogT"])
    ms = osc.find_ocm(env, conv="saio", Ns=(240, 300), tol=0.08)
    ms = [m for m in ms if 0.1 < m["omega_r"] < 1.3 and m["eta"] > 0.05 and m["frac_outer"] > 0.5]
    m = ms[0] if ms else dict(omega_r=np.nan, eta=np.nan, period_days=np.nan, conv_err=np.nan)
    return dict(variant=name, logL=logL, Teff=env.Teff, omega_r=m["omega_r"], eta=m["eta"],
                period_days=m["period_days"], conv_err=m.get("conv_err"))


if __name__ == "__main__":
    tasks = [(n, L) for n in ("base", "alpha1.2_cool") for L in (3.0, 3.2, 3.4, 3.5, 3.6, 3.8, 4.0)]
    with Pool(4) as pool:
        df = pd.DataFrame(pool.map(one, tasks))
    df.to_csv(ROOT / "results" / "ocm_saio_hires.csv", index=False)
    print(df.round(3).to_string())
