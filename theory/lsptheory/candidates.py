"""Analytic scalings for the LSP 'clock / driver' candidates.

Each function returns what the candidate says about the observables we have:
  - d logit(LSP) / d[M/H] at fixed L (sign and rough size)
  - P_LSP / P_puls (does sequence D run parallel to the pulsation sequences?)
  - whether Miras should lose the LSP
These are scalings, not fits.
"""
from __future__ import annotations

import numpy as np

from . import star

# Moe, Kratter & Badenes 2019 (ApJ 875, 61): close (a < 10 au) binary fraction
# of solar-type stars vs [Fe/H], bias-corrected.
MOE19_FEH = np.array([-3.0, -1.0, -0.2, 0.5])
MOE19_FRAC = np.array([0.53, 0.40, 0.24, 0.10])


def logit(p):
    p = np.asarray(p, float)
    return np.log(p / (1 - p))


def binary_fraction(mh):
    return np.interp(mh, MOE19_FEH, MOE19_FRAC)


def binary_beta(mh_lo=-1.0, mh_hi=0.5):
    """Log-odds slope per dex if LSP ∝ close-binary fraction (companion scenario).

    Upper bound on the size: only a narrow separation range makes an LSP, and
    the LSP fraction is not the binary fraction itself.  For small fractions the
    log-odds slope ~ d ln f / d[M/H], which is what we return.
    """
    f_lo, f_hi = binary_fraction(mh_lo), binary_fraction(mh_hi)
    return float(np.log(f_hi / f_lo) / (mh_hi - mh_lo))


def kepler_ratio(r_over_R, Q=star.Q_1O):
    """P_Kepler(r) / P_puls.  Both scale as rho^-1/2, so the ratio depends only
    on r/R*: sequence D parallel to the pulsation sequences comes for free."""
    return 2 * np.pi * np.asarray(r_over_R, float) ** 1.5 / star.p_puls_in_tdyn(Q)


def kepler_radius_for_ratio(ratio, Q=star.Q_1O):
    return (np.asarray(ratio, float) * star.p_puls_in_tdyn(Q) / (2 * np.pi)) ** (2 / 3)


def radius_dlog_dmh():
    """d log R / d[M/H] at fixed L, M (via Teff)."""
    return -2 * star.DLOGT_DMH


def convective_turnover_dlog_dmh():
    """Saio+2015-type oscillatory convective modes: P ~ tau_conv ~ (M_env R^2/L)^(1/3).
    At fixed L, M only R changes with [M/H]."""
    return (2 / 3) * radius_dlog_dmh()


SUMMARY = [
    # id, name, beta sign at fixed L, ratio parallel?, Mira loses LSP?, integer locking?
    dict(id="S-dust", name="浮遊殻＋ダスト（失敗した風）",
         beta="明るいAGB(L≳2500)で強く負、RGB上部では0か正", parallel="はい(殻高度~2R*)",
         mira="はい(Γ≥1で風に移行)", lock="弱く出る(離散衝撃波)"),
    dict(id="S-heat", name="浮遊殻＋非ダスト支持（彩層・衝撃波加熱）",
         beta="RGB上部で負になり得るが向きは較正次第", parallel="はい",
         mira="条件付き", lock="弱く出る"),
    dict(id="BIN", name="伴星＋塵の雲（対抗説）",
         beta="全光度で負(約-1/dex, Moe+2019の近接連星率)", parallel="はい(公転~2R*)",
         mira="理由なし", lock="出ない"),
    dict(id="CD", name="対流双極子（Saio+2015）",
         beta="固定L・Mではほぼ0（質量経由のみ）", parallel="ほぼ",
         mira="不明", lock="出ない"),
]
