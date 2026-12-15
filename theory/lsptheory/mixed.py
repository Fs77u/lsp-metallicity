"""Mixed model: structural clock + one metal "thermostat" that sets BOTH the
onset (linear damping) and the saturation (nonlinear damping) of the LSP mode.

Why a mixed model
-----------------
P4 (PR #8) found gamma* = 1.38 for all stars: shrinking the amplitude alone
explains ~70 % of the metal effect.  So metals might also change whether the
mode is excited at all.  This module puts both effects in one amplitude
equation and lets the data decide how much each contributes.

Amplitude equation (Landau / Hopf normal form; the period is fixed by the
deep structure, so it does not enter):

    dA/dt = [ g - q Z^a ] A  -  Z^gamma A^3              (Z in solar units)

    g          driving of the structural mode (deep, metal-blind; lognormal
               star-to-star scatter sigma_g, median 1)
    q Z^a      linear damping by the metal-cooled thin layer (onset effect)
    Z^gamma A^3  nonlinear damping by the same layer (saturation effect)

Steady state: A^2 = (g - q Z^a) / Z^gamma  if g > q Z^a, else A = 0.

The "thermostat" (physics of the saturation, task A2)
-----------------------------------------------------
Above the photosphere (tau < 1) the gas is optically thin and loses heat
at a rate  rho*Lambda(T, Z).  The mode compresses this layer periodically,
x = dT/T = a cos(wt).  The mode loses energy at a rate proportional to the
cycle average <x * dLambda>.  Because Lambda rises steeply with T
(Boltzmann factor exp(-T*/T), theta = T*/T0 ~ 6-12), expanding gives

    <x dLambda>/Lambda0 = theta <x^2>  +  (theta^3/6 - theta^2 + theta) <x^4> + ...
                        = theta a^2/2  +  (3/8)(theta^3/6 - theta^2 + theta) a^4

The a^2 term is a LINEAR damping, the a^4 term a CUBIC (saturating) damping.
Both are proportional to Lambda0, i.e. to the coolant's metal scaling Z^gamma:
  H- (electrons from Na, K, Ca, Mg, Fe; Saha)       gamma = 0.5
  Ca II, Mg II, Fe II lines excited by metal e-   gamma = 1.5
So one coolant predicts a = gamma ("locking"), and the ratio of the cubic to
the linear coefficient is fixed by theta, not by Z.  The gas must be optically
thin for this; in optically thick layers more metals mean slower cooling
(Gemini objection, PR #6), which is why the thermostat sits above tau ~ 1.
"""
from __future__ import annotations

import numpy as np

K_B_EV = 8.617333e-5

# coolant: (metal exponent gamma, excitation/ionization energy in eV that sets T*)
COOLANTS = {
    "H- (metal electrons)": (0.5, 6.0 / 2),   # n_e ~ sqrt(Z) exp(-chi/2kT), chi~6 eV
    "Ca II H&K": (1.5, 3.1),
    "Mg II h&k": (1.5, 4.4),
    "Fe II": (1.5, 2.5),
}


def landau_ratio(theta):
    """Cubic/linear damping ratio from the cooling curve's steepness theta=T*/T0
    (coefficient of a^4 over coefficient of a^2 in the cycle-averaged loss)."""
    return 0.75 * (theta**2 / 6 - theta + 1)


def thermostat_table(T0_list=(3000.0, 4000.0, 5000.0)):
    rows = []
    for name, (gam, e) in COOLANTS.items():
        for T0 in T0_list:
            th = e / (K_B_EV * T0)
            rows.append(dict(coolant=name, gamma=gam, T0=T0, theta=th,
                             cubic_over_linear=landau_ratio(th)))
    return rows


def population(mh_true, gamma, a, q, sig_g, sig_A=0.15, rng=None):
    """True LSP amplitudes (arbitrary units) for stars with true [M/H]."""
    rng = np.random.default_rng(1) if rng is None else rng
    Z = 10.0 ** np.asarray(mh_true, float)
    g = np.exp(sig_g * rng.standard_normal(Z.size))
    eta = g - q * Z**a
    A = np.sqrt(np.clip(eta, 0, None) / Z**gamma)
    A = A * 10 ** (sig_A * rng.standard_normal(Z.size))      # geometry/projection scatter
    return A, eta > 0


def deconvolve(mh_meas, sig_mh):
    """Shrink measured [M/H] toward the mean so that adding sig_mh noise again
    reproduces the observed spread (true-value proxy for simulations)."""
    m = np.nanmean(mh_meas)
    v = np.nanvar(mh_meas)
    s = np.sqrt(max(v - sig_mh**2, 0.05 * v) / v)
    return m + (mh_meas - m) * s
