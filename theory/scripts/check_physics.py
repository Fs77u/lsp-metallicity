"""Physical sanity checks of the hovering-shell model (writes results/physics_checks.csv).

  python theory/scripts/check_physics.py

1. Clock stability: cycle-to-cycle scatter (CV) and O-C drift of the model LSP,
   with and without noise.  Observed LSP periods are stable within errors over
   ~25,000 d (Percy & Deibert 2016), i.e. CV << 0.1.
2. Velocities: range of shell velocity [km/s].  Observed LSP RV full amplitude
   2-7 km/s, typically 3.5 km/s (Nicholls+2009).
3. Support budget: gas temperature needed for thermal pressure to carry a
   fraction Gamma of gravity at r = 2 R*, and the equivalent turbulent speed.
4. Obscuration mass: shell mass needed for a 0.5 mag dimming over the whole disc
   for a given mass opacity kappa, and the power needed to hold it at 2 R*.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from lsptheory import star  # noqa: E402
from lsptheory.population import PopConfig, run  # noqa: E402

G, MSUN, RSUN, LSUN, KB, MH = 6.674e-8, 1.989e33, 6.957e10, 3.828e33, 1.381e-16, 1.673e-24
YEAR = 3.156e7


def stability_rows(n=400, t_total=2000.0):
    rng = np.random.default_rng(5)
    L = 10 ** rng.uniform(np.log10(800), np.log10(6000), n)
    mh = rng.uniform(-1.0, 0.3, n)
    rows = []
    for su, st in [(0.0, 0.0), (0.1, 0.02), (0.3, 0.05)]:
        for name, cfg in [("dust", PopConfig(gam0=1.0)), ("heat", PopConfig(gam0=0.15, gam_th0=0.45))]:
            cfg.shell_kw = dict(sigma_u=su, sigma_t=st)
            d = run(L, mh, cfg, seed=3, t_total=t_total)
            res = d["res"]
            M, R = d["M"], star.radius(L, d["T"])
            vk = star.vkep_kms(M, R)
            cv, oc, dv = [], [], []
            for i in np.nonzero(d["label"] == "lsp")[0]:
                c = res.cross_times[i]
                if len(c) < 15:
                    continue
                iv = np.diff(c)
                cv.append(iv.std() / iv.mean())
                k = np.arange(len(c))
                a, b = np.polyfit(k, c, 1)
                oc.append(np.std(c - (a * k + b)) / a)
                dv.append((res.v_max[i] - res.v_min[i]) * vk[i])
            cv, oc = np.array(cv), np.array(oc)
            rows.append(dict(check="clock", variant=name, sigma_u=su, sigma_t=st, n_lsp=len(cv),
                             cv_median=np.median(cv), frac_cv_lt_0p1=np.mean(cv < 0.1),
                             oc_over_P_median=np.median(oc), dv_kms_median=np.median(dv)))
    return rows


def support_rows(M=1.2, L=2000.0, mu=1.3):
    T = float(star.teff(L, M, 0.0))
    R = float(star.radius(L, T)) * RSUN
    r = 2 * R
    rows = []
    for gam in (0.2, 0.45, 0.7):
        # hydrostatic support: P/rho = c^2 with dP/dr ~ -P/r needs c^2 ~ gam * GM/r
        c2 = gam * G * M * MSUN / r
        rows.append(dict(check="support", gamma=gam, T_needed_K=c2 * mu * MH / KB,
                         v_turb_kms=np.sqrt(c2) / 1e5, R_rsun=R / RSUN))
    return rows


def obscuration_rows(M=1.2, L=2000.0, p_lsp_days=800.0, dmag=0.5):
    T = float(star.teff(L, M, 0.0))
    R = float(star.radius(L, T)) * RSUN
    r = 2 * R
    tau = dmag / 1.086
    rows = []
    for kappa in (0.01, 0.1, 1.0, 10.0):
        m = tau * 4 * np.pi * r**2 / kappa
        e_lift = G * M * MSUN * m * (1 / R - 1 / r)
        power = e_lift / (p_lsp_days * 86400)
        rows.append(dict(check="obscuration", kappa_cm2_g=kappa, shell_mass_msun=m / MSUN,
                         lift_power_lsun=power / LSUN, lift_power_over_L=power / (L * LSUN),
                         equiv_mdot_msun_yr=m / MSUN / (p_lsp_days / 365.25)))
    return rows


def main():
    out = HERE.parent / "results"
    out.mkdir(exist_ok=True)
    rows = stability_rows() + support_rows() + obscuration_rows()
    df = pd.DataFrame(rows)
    df.to_csv(out / "physics_checks.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        for k, g in df.groupby("check", sort=False):
            print(g.dropna(axis=1, how="all").to_string(index=False, float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main()
