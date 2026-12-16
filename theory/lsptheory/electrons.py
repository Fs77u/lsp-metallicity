"""Who supplies the free electrons in a cool giant's upper photosphere?

H- (the main continuous opacity and the coolant proposed for the "thermostat"
layer, PR #12) needs free electrons.  Below ~5000 K hydrogen is neutral, so the
electrons come from metals with low ionization energy.  This module solves the
Saha balance for the main donors and returns each element's share of n_e,
and how n_e responds to a change of each element's abundance.

Simplifications (fine for an order-of-magnitude answer):
  * only neutral <-> singly ionized; second ionization ignored (T < 5000 K)
  * partition functions fixed at representative values for 3000-4000 K
  * molecules ignored except an optional crude removal of Na, K into
    nothing (they mainly stay atomic at these T) -- i.e. none.
  * H ionization included (matters only above ~5000 K)
"""
from __future__ import annotations

import numpy as np

K_B = 1.380649e-16      # erg/K
K_B_EV = 8.617333e-5    # eV/K
SAHA_C = 2.4148e15      # (2 pi m_e k / h^2)^1.5 in cm^-3 K^-1.5

# element: (log eps solar [Asplund+2009], chi_I [eV], U0, U1)
ELEMENTS = {
    "H":  (12.00, 13.598, 2.0, 1.0),
    "Na": (6.24, 5.139, 2.0, 1.0),
    "K":  (5.03, 4.341, 2.0, 1.0),
    "Ca": (6.34, 6.113, 1.0, 2.2),
    "Al": (6.45, 5.986, 5.8, 1.0),
    "Mg": (7.60, 7.646, 1.0, 2.0),
    "Fe": (7.50, 7.902, 28.0, 40.0),
    "Si": (7.51, 8.152, 9.2, 5.7),
    "Ti": (4.95, 6.828, 25.0, 50.0),
    "Cr": (5.64, 6.767, 7.5, 6.0),
    "Mn": (5.43, 7.434, 6.0, 7.0),
    "Ni": (6.22, 7.640, 27.0, 10.0),
}
DONORS = [e for e in ELEMENTS if e != "H"]


def saha_K(el, T):
    """n_+ n_e / n_0 for element el at temperature T (cm^-3)."""
    _, chi, u0, u1 = ELEMENTS[el]
    return SAHA_C * T**1.5 * 2 * u1 / u0 * np.exp(-chi / (K_B_EV * T))


def electron_budget(T, log_pg, xh=None):
    """Solve for n_e at temperature T [K] and gas pressure 10**log_pg [dyn cm^-2].

    xh: dict of [X/H] (dex) per element; missing elements are solar.
    Returns (n_e, shares) where shares[el] is that element's fraction of n_e.
    """
    xh = xh or {}
    eps = {e: 10 ** (ELEMENTS[e][0] - 12 + (xh.get(e, 0.0) if e != "H" else 0.0)) for e in ELEMENTS}
    ntot = 10**log_pg / (K_B * T)          # ~ n_H(1+0.1 He) + n_e; n_e << n
    nH = ntot / 1.1
    lo, hi = -10.0, np.log(ntot)
    for _ in range(200):                    # bisection in ln n_e
        mid = 0.5 * (lo + hi)
        ne = np.exp(mid)
        supply = sum(eps[e] * nH * (saha_K(e, T) / ne) / (1 + saha_K(e, T) / ne) for e in ELEMENTS)
        if supply > ne:
            lo = mid
        else:
            hi = mid
    ne = np.exp(0.5 * (lo + hi))
    shares = {e: eps[e] * nH * (saha_K(e, T) / ne) / (1 + saha_K(e, T) / ne) / ne for e in ELEMENTS}
    return ne, shares


def donor_weights(T, log_pg, xh=None):
    """Shares of n_e by the metal donors only (renormalized to 1)."""
    _, sh = electron_budget(T, log_pg, xh)
    tot = sum(sh[e] for e in DONORS)
    return {e: sh[e] / tot for e in DONORS}


def dlnne_dxh(T, log_pg, el, xh=None, h=0.05):
    """d ln n_e / d [X/H] (per dex) for one element, holding the others fixed."""
    xh = dict(xh or {})
    base = xh.get(el, 0.0)
    xh[el] = base + h
    up, _ = electron_budget(T, log_pg, xh)
    xh[el] = base - h
    dn, _ = electron_budget(T, log_pg, xh)
    return (np.log(up) - np.log(dn)) / (2 * h)


def electron_index(xh_table, weights):
    """[e/H]-like index: log10 sum_i w_i 10^[X_i/H] (0 for the Sun).
    n_e scales as 10^(index/2) when metals supply the electrons (Saha, n_e^2 ~ sum)."""
    s = 0.0
    for e, w in weights.items():
        s = s + w * 10.0 ** np.asarray(xh_table[e], float)
    return np.log10(s)
