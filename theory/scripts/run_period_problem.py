"""Saio-type oscillatory convective modes: can the outer layers lengthen the period?

For a grid of red-giant envelopes (MESA opacities/EOS, lsptheory.envelope) we
solve the linear non-adiabatic dipole problem (lsptheory.oscill) and record the
oscillatory convective mode (OCM) and the radial first-overtone frequency.

The clock test is dimensionless:  P_OCM / P_1O = omega_1O / omega_r.
Observed (Gaia DR4 field LSP stars on the first-overtone sequence, PR #1):
median 9 (we use 7-11 as the target band); LMC sequence D / C' is similar.

    python theory/scripts/run_period_problem.py [--quick] [--procs 4]

Writes theory/results/ocm_scan.csv (one row per mode) and ocm_best.csv.
"""
from __future__ import annotations

import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lsptheory import envelope as en  # noqa: E402
from lsptheory import oscill as osc  # noqa: E402

OUT = ROOT / "results"


def teff_lmc(logL):
    """Observed LMC sequence-D giants (Saio+2015 Fig. 1, 2MASS J-K): log Teff vs log L."""
    return 10 ** (3.57 - 0.10 * (logL - 3.5))


BASE = dict(M=1.3, alpha=1.9, Z=0.008, f_turb=0.0, g_red_atm=0.0, dlogT=0.0, M_core=None)
VARIANTS = {
    "base": {},
    "alpha1.2_cool": dict(alpha=1.2, dlogT=-0.10),   # Saio's alpha=1.2 track: ~0.1 dex cooler
    "alpha1.2_sameTeff": dict(alpha=1.2),
    "alpha2.5_sameTeff": dict(alpha=2.5),
    "M0.8_thin": dict(M=0.8),
    "M0.65_verythin": dict(M=0.65),
    "M2.0": dict(M=2.0),
    "turb1/3": dict(f_turb=1 / 3),
    "turb1": dict(f_turb=1.0),
    "Z0.002": dict(Z=0.002, dlogT=0.027),
    "Z0.0004": dict(Z=0.0004, dlogT=0.059),
    "extatm0.5": dict(g_red_atm=0.5),
}
CONVS = ("saio", "dLc")


CACHE = OUT / "ocm_cache"


def run_one(task):
    name, logL, conv = task
    f = CACHE / f"{name.replace('/', '_')}_{logL:.2f}_{conv}.csv"
    if f.exists():
        return pd.read_csv(f).to_dict("records")
    rows = _run_one(task)
    CACHE.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows if rows else [dict(variant=name, conv=conv, logL=logL)]).to_csv(f, index=False)
    return rows


def _run_one(task):
    name, logL, conv = task
    q = dict(BASE, **VARIANTS[name])
    T = teff_lmc(logL) * 10 ** q["dlogT"]
    p = en.EnvParams(M=q["M"], L=10 ** logL, alpha=q["alpha"], Z=q["Z"], f_turb=q["f_turb"],
                     g_red_atm=q["g_red_atm"], M_core=q["M_core"])
    rows = []
    try:
        if p.M <= p.core_mass() + 0.02:
            return rows
        env = en.model_at(p, T)
        modes = osc.find_ocm(env, conv=conv)
        try:
            _, om_rad = osc.radial_periods(env, N=140, logT_in=6.3)
            om1o = float(om_rad[1]) if len(om_rad) > 1 else np.nan
            omF = float(om_rad[0])
        except Exception:  # noqa: BLE001
            om1o = omF = np.nan
        base = dict(variant=name, conv=conv, logL=logL, Teff=T, R=env.R, tdyn_d=env.tdyn_days,
                    M=p.M, Mcore=p.core_mass(), alpha=p.alpha, Z=p.Z, f_turb=p.f_turb,
                    g_red_atm=p.g_red_atm, omega_F=omF, omega_1O=om1o)
        if not modes:
            rows.append(dict(base, rank=0, omega_r=np.nan, eta=np.nan, period_days=np.nan, frac_outer=np.nan))
        for k, m in enumerate(modes[:4]):
            rows.append(dict(base, rank=k + 1, omega_r=m["omega_r"], eta=m["eta"],
                             period_days=m["period_days"], frac_outer=m["frac_outer"], conv_err=m["conv_err"]))
    except Exception as e:  # noqa: BLE001
        rows.append(dict(variant=name, conv=conv, logL=logL, error=repr(e)[:200]))
    return rows


def best(df):
    # OCM: confined to the outer layers, below the radial fundamental (omega_F ~ 1.8),
    # and violently/clearly growing (eta > 0.05); excludes unstable p modes and the
    # slow (eta ~ 0.01) thermal family
    ok = df[(df.frac_outer > 0.5) & df.omega_r.between(0.1, 1.3) & (df.eta > 0.05)]
    b = ok.sort_values("eta", ascending=False).groupby(["variant", "conv", "logL"]).head(1)
    b = b.assign(ratio_1O=b.omega_1O / b.omega_r, observable=b.omega_r <= b.eta)
    return b.sort_values(["variant", "conv", "logL"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--variants", default="")
    a = ap.parse_args()
    Ls = [3.5] if a.quick else [3.0, 3.2, 3.4, 3.5, 3.6, 3.8, 4.0]
    names = a.variants.split(",") if a.variants else (["base"] if a.quick else list(VARIANTS))
    tasks = [(n, L, c) for n in names for L in Ls for c in CONVS]
    with Pool(a.procs) as pool:
        rows = [r for rs in pool.imap_unordered(run_one, tasks) for r in rs]
    df = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    tag = "_quick" if a.quick else ""
    df.to_csv(OUT / f"ocm_scan{tag}.csv", index=False)
    b = best(df)
    b.to_csv(OUT / f"ocm_best{tag}.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_rows", 500):
        print(b[["variant", "conv", "logL", "Teff", "omega_r", "eta", "period_days", "omega_1O", "ratio_1O", "observable"]].round(3))


if __name__ == "__main__":
    main()
