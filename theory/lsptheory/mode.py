"""Structural clock + metallicity-dependent damping (minimal Hopf model).

The LSP is taken to be a self-excited global mode whose PERIOD is fixed by
stellar structure (e.g. Saio+2015 oscillatory convective dipole modes; period
ratio to the pulsation ~ constant), so metallicity does not move the clock.
Metallicity enters only through the net growth rate

    eta = g - k * Z**gamma        g: driving (star-to-star lognormal scatter)
                                  k Z^gamma: radiative damping by metal opacity
                                  (lines/molecules), stronger at high Z

Near onset the amplitude saturates as in a Hopf bifurcation, A = sqrt(eta) for
eta > 0 (A in units where the cubic saturation coefficient is 1), and noise of
strength s produces phase diffusion D = s^2 / (2 A^2).  An LSP is detected when
A > A_det.  Only two shape parameters (gamma, scatter of g) matter once the
overall scales are fixed by the observed LSP fraction and slope.
"""
from __future__ import annotations

import numpy as np


def population(mh, gamma, sig_g, g0, k=1.0, rng=None, where="growth"):
    """where='growth': metals damp the linear growth, eta = g - k Z^gamma, A = sqrt(eta).
    where='saturation': metals set the nonlinear saturation, eta = g - k,
    A = sqrt(eta / Z^gamma) (radiative losses grow with amplitude)."""
    rng = np.random.default_rng(0) if rng is None else rng
    Z = 10.0 ** np.asarray(mh, float)
    g = g0 * np.exp(sig_g * rng.standard_normal(Z.size))
    if where == "growth":
        eta = g - k * Z ** gamma
        A = np.sqrt(np.clip(eta, 0, None))
    else:
        eta = g - k
        A = np.sqrt(np.clip(eta, 0, None) / Z ** gamma)
    return eta, A


def phase_wander(A, s):
    """Phase diffusion per cycle (in cycles) for amplitude A and noise s."""
    with np.errstate(divide="ignore"):
        return np.sqrt(s**2 / (2 * A**2)) / (2 * np.pi)
