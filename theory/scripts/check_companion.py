"""Can a companion lighter than 0.08 Msun still be the LSP clock?

If the LSP radial-velocity curve (full amplitude ~3.5 km/s, Nicholls+2009) is the
giant's orbital reflex, the giant's own orbit has a = K P / (2 pi sin i), which
is fixed by the observables and does NOT depend on the companion mass.  So the
photocentre wobble seen by Gaia is fixed too (for a dark companion), and a
lighter companion cannot hide.  This script tabulates m sin i and the wobble.

  python theory/scripts/check_companion.py   -> results/companion_check.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

G, MSUN, AU, DAY = 6.674e-8, 1.989e33, 1.496e13, 86400.0
GAIA_FLOOR_MAS = 0.065   # Li & Wang 2026 (arXiv:2612.07955) single-transit excess-noise floor


def msini(K_kms, P_d, M_msun):
    K, P, M = K_kms * 1e5, P_d * DAY, M_msun * MSUN
    m = 0.0
    for _ in range(20):
        m = K * (P / (2 * np.pi * G)) ** (1 / 3) * (M + m) ** (2 / 3)
    return m / MSUN


def main():
    rows = []
    for M in (1.0, 1.5):
        for P in (400, 800, 1200):
            for K in (1.0, 1.75, 3.5):
                a_g = K * 1e5 * P * DAY / (2 * np.pi) / AU   # giant's orbit, sin i = 1
                for d_kpc in (0.5, 1.0):
                    wob = a_g / d_kpc  # mas (AU / kpc = mas)
                    rows.append(dict(M_giant=M, P_lsp_d=P, K_kms=K, m_sini_msun=msini(K, P, M),
                                     a_giant_mAU=a_g * 1e3, d_kpc=d_kpc, wobble_mas=wob,
                                     wobble_over_floor=wob / GAIA_FLOOR_MAS))
    df = pd.DataFrame(rows)
    out = Path(__file__).resolve().parents[1] / "results" / "companion_check.csv"
    df.to_csv(out, index=False)
    print(df[(df.K_kms == 1.75)].to_string(index=False, float_format=lambda x: f"{x:.3g}"))


if __name__ == "__main__":
    main()
