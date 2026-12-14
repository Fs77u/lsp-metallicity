"""Rough stellar scalings for luminous red giants (AGB / upper RGB).

All relations are deliberately simple power laws so that the metallicity
dependence of each ingredient is explicit and easy to change.  They are
order-of-magnitude calibrations, not stellar-evolution output.
"""
from __future__ import annotations

import numpy as np

TSUN = 5772.0
# Pulsation constants Q [d] for P = Q * M^-1/2 * R^3/2 (M, R in solar units).
Q_FM = 0.080   # fundamental (Mira-like)
Q_1O = 0.040   # first overtone (SRV / OSARG-like)
# Dynamical time t_dyn = sqrt(R^3 / GM) in days for M=R=1 (solar).
TDYN_SUN_DAYS = 0.018437
# Temperature shift with metallicity at fixed L: metal-poor giants are hotter.
DLOGT_DMH = -0.045   # d log Teff / d[M/H]
DLOGT_DLOGL = -0.10  # d log Teff / d log L along the upper giant branch
DLOGT_DLOGM = 0.05
LOGT_REF = np.log10(3300.0)  # Teff at L=4000 Lsun, M=1.2 Msun, [M/H]=0
L_REF, M_REF = 4000.0, 1.2
T_COND = 1200.0      # dust condensation temperature [K] (Fe-free silicates)
RC_COEF = 0.25       # r_c / R* = RC_COEF * (Teff / T_COND)^2  (~1.9 R* at 3300 K)


def teff(L, M, mh):
    L, M, mh = np.broadcast_arrays(np.asarray(L, float), np.asarray(M, float), np.asarray(mh, float))
    return 10 ** (LOGT_REF + DLOGT_DLOGL * np.log10(L / L_REF)
                  + DLOGT_DLOGM * np.log10(M / M_REF) + DLOGT_DMH * mh)


def radius(L, T):
    """Stellar radius in solar units from L [Lsun] and Teff [K]."""
    return np.sqrt(L) * (TSUN / np.asarray(T, float)) ** 2


def tdyn_days(M, R):
    return TDYN_SUN_DAYS * np.asarray(R, float) ** 1.5 / np.sqrt(M)


def period_days(M, R, Q=Q_1O):
    return Q * np.asarray(R, float) ** 1.5 / np.sqrt(M)


def p_puls_in_tdyn(Q=Q_1O):
    """Pulsation period in units of t_dyn: a constant (both scale as rho^-1/2)."""
    return Q / TDYN_SUN_DAYS


def r_cond(T):
    """Dust condensation radius in stellar radii."""
    return RC_COEF * (np.asarray(T, float) / T_COND) ** 2


def vkep_kms(M, R):
    return 436.7 * np.sqrt(np.asarray(M, float) / np.asarray(R, float))


def mbol(L):
    return 4.74 - 2.5 * np.log10(L)


def m_rp(L):
    """Very rough absolute RP magnitude of a cool giant: M_RP ~ M_bol - 0.4
    (puts the RGB tip, M_bol ~ -3.6, at M_RP ~ -4.0, close to the TRGB in I)."""
    return mbol(L) - 0.4


def l_from_mrp(mrp):
    return 10 ** ((4.74 - (np.asarray(mrp, float) + 0.4)) / 2.5)
