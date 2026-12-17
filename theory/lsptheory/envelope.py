"""Static envelope models of luminous red giants (RGB tip / early AGB).

Integrates hydrostatic equilibrium + mixing-length convection inward from an
optically thin outer boundary (tau_top) with constant luminosity, using the
MESA opacity / EOS tables (microphys.py).  The effective temperature is found
by shooting so that the envelope mass fits on top of a compact core
(M_r = M_core at r = r_core): this is the usual "Hayashi-line" envelope fit, so
the mixing length alpha, metallicity, envelope mass and turbulent pressure all
change the stellar radius self-consistently, as in Saio et al. (2015).

Options that change the outer layers (the question of the period problem):
  alpha       mixing length in pressure scale heights
  f_turb      turbulent pressure P_t = f_turb * rho * v_conv^2 (0 = none)
  Z           metallicity (opacity + EOS)
  M, M_core   total and core mass (a thin envelope = strong past mass loss)
  g_red_atm   fractional reduction of effective gravity at tau<1 (dynamically
              extended / shock-levitated atmosphere), 0 = static

Mixing length theory follows Kippenhahn, Weigert & Weiss (2012), eq. 7.18.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import RectBivariateSpline

from . import microphys as mp

G = 6.674e-8
C_LIGHT = 2.99792458e10
SIGMA_SB = 5.6704e-5
MSUN, RSUN, LSUN = 1.989e33, 6.957e10, 3.828e33


@dataclass
class EnvParams:
    M: float = 1.2           # total mass [Msun]
    L: float = 3000.0        # luminosity [Lsun]
    alpha: float = 1.9
    Z: float = 0.008
    M_core: float | None = None   # default: core-mass--luminosity relation
    r_core: float = 0.03     # [Rsun]
    f_turb: float = 0.0
    g_red_atm: float = 0.0
    tau_top: float = 1e-4
    dlnP: float = 0.02
    kap_lowT: float = 1.0    # multiplier on the low-T (molecular) opacity table

    def core_mass(self):
        if self.M_core is not None:
            return self.M_core
        # Paczynski-type AGB relation, L = 59250 (Mc - 0.495) (Boothroyd & Sackmann 1988)
        # merged smoothly with the RGB relation L ~ 2.3e5 Mc^6 below the tip
        mc_agb = 0.495 + self.L / 59250.0
        mc_rgb = (self.L / 2.3e5) ** (1 / 6)
        return float(max(min(mc_agb, mc_rgb), 0.42)) if self.L < 2500 else float(mc_agb)


class Micro:
    """Cached microphysics with a fast rho(P, T) lookup table."""

    _cache: dict = {}

    def __new__(cls, Z, kap_lowT=1.0):
        key = (Z, kap_lowT)
        if key in cls._cache:
            return cls._cache[key]
        self = super().__new__(cls)
        self.eos = mp.EOS(Z)
        self.kap = mp.Opacity(Z, scale_lowT=kap_lowT)
        lT = np.arange(3.0, 7.61, 0.01)
        lP = np.arange(-2.0, 17.01, 0.02)
        TT, PP = np.meshgrid(lT, lP, indexing="ij")
        lr = self.eos.rho_from_PT(10 ** PP, TT)
        self.rho_spl = RectBivariateSpline(lT, lP, lr, kx=3, ky=3)
        cls._cache[key] = self
        return self

    def state(self, lnP, lnT):
        lP, lT = lnP / np.log(10), lnT / np.log(10)
        lr = self.rho_spl(lT, lP, grid=False)
        e = self.eos(lr, lT)
        lk, kT, kr = self.kap(lr, lT)
        e["kappa"], e["kT"], e["krho"] = 10 ** lk, kT, kr
        return e


def mlt(nabla_rad, nabla_ad, U):
    """Return nabla, nabla - nabla_e for KWW eq. 7.18 (vectorised)."""
    nabla_rad, nabla_ad, U = np.broadcast_arrays(*(np.asarray(a, float) for a in (nabla_rad, nabla_ad, U)))
    W = nabla_rad - nabla_ad
    conv = W > 0
    x = np.zeros_like(W)
    # solve x^3 + (8U/9) x^2 + (16U^2/9) x - (8U/9) W = 0, x = zeta - U >= 0 (Newton, monotone)
    if np.any(conv):
        Uc, Wc = U[conv], W[conv]
        xc = np.minimum(Wc ** 0.5, np.cbrt(8 * Uc * Wc / 9))
        for _ in range(60):
            f = xc ** 3 + 8 * Uc / 9 * xc ** 2 + 16 * Uc ** 2 / 9 * xc - 8 * Uc * Wc / 9
            df = 3 * xc ** 2 + 16 * Uc / 9 * xc + 16 * Uc ** 2 / 9
            step = f / df
            xc = np.maximum(xc - step, xc * 0.1)
            if np.all(np.abs(step) <= 1e-12 * (xc + 1e-30)):
                break
        x[conv] = xc
    zeta = x + U
    nabla = np.where(conv, zeta ** 2 - U ** 2 + nabla_ad, nabla_rad)
    nme = np.where(conv, x ** 2, 0.0)
    return nabla, nme


@dataclass
class Envelope:
    p: EnvParams
    Teff: float
    R: float          # photospheric radius (tau=2/3) [Rsun]
    prof: dict = field(repr=False)
    mismatch: float = 0.0

    @property
    def tdyn_days(self):
        return np.sqrt((self.R * RSUN) ** 3 / (G * self.p.M * MSUN)) / 86400


def _local(micro, p, lnP, lnT, r, Mr, tau, Lsun):
    st = micro.state(lnP, lnT)
    P, rho, T, kap = st["P"], st["rho"], st["T"], st["kappa"]
    g = G * Mr * MSUN / (r * RSUN) ** 2
    L = Lsun * LSUN
    nab_rad = 3 * kap * L * P / (16 * np.pi * mp.A_RAD * C_LIGHT * G * Mr * MSUN * T ** 4)
    phi = 0.0
    if p.g_red_atm > 0:
        # extended atmosphere: effective gravity reduced smoothly at tau<1
        g = g * (1 - p.g_red_atm * np.exp(-tau))
        nab_rad = nab_rad / (1 - p.g_red_atm * np.exp(-tau))
    for _ in range(3 if p.f_turb > 0 else 1):
        geff = g / (1 + phi)
        Hp = P / (rho * geff)
        lm = p.alpha * Hp
        U = 3 * mp.A_RAD * C_LIGHT * T ** 3 / (st["Cp"] * rho ** 2 * kap * lm ** 2) * np.sqrt(8 * Hp / (geff * st["delta"]))
        nr = nab_rad * (1 + phi)  # radiative gradient w.r.t. thermal pressure with reduced g
        nab, nme = mlt(nr, st["nabla_ad"], U)
        vc2 = geff * st["delta"] * nme * lm ** 2 / (8 * Hp)
        phi = p.f_turb * rho * vc2 / P
    return dict(st=st, g=g, geff=geff, Hp=Hp, nabla=nab, nabla_rad=nr, nme=nme, vc=np.sqrt(vc2), U=U, phi=phi)


def _rhs(micro, p, lnP, y):
    r, Mr, lnT, tau = y
    loc = _local(micro, p, lnP, lnT, r, Mr, tau, p.L)
    st = loc["st"]
    P, rho = st["P"], st["rho"]
    drdlnP = -P / (rho * loc["geff"]) / RSUN
    dMdlnP = 4 * np.pi * (r * RSUN) ** 2 * rho * drdlnP * RSUN / MSUN
    dlnT = loc["nabla"]
    dtau = -st["kappa"] * rho * drdlnP * RSUN
    return np.array([drdlnP, dMdlnP, dlnT, dtau]), loc


def integrate(p: EnvParams, Teff: float, keep=False, stop_T=None):
    """Integrate inward from tau_top for a given Teff.  Returns mismatch and profile."""
    micro = Micro(p.Z, p.kap_lowT)
    R0 = np.sqrt(p.L * LSUN / (4 * np.pi * SIGMA_SB * Teff ** 4)) / RSUN
    g0 = G * p.M * MSUN / (R0 * RSUN) ** 2
    # outer boundary: Eddington grey T(tau); P from tau = kappa P / g (iterate)
    T0 = Teff * (0.75 * (p.tau_top + 2 / 3)) ** 0.25
    lnT0 = np.log(T0)
    P0 = 1.0
    for _ in range(50):
        st = micro.state(np.log(P0), lnT0)
        Pn = p.tau_top * g0 * (1 - p.g_red_atm) / st["kappa"]
        if abs(np.log(Pn / P0)) < 1e-8:
            break
        P0 = np.sqrt(P0 * Pn)
    y = np.array([R0, p.M, lnT0, p.tau_top])
    lnP = np.log(P0)
    h = p.dlnP
    Mc, rc = p.core_mass(), p.r_core
    out = [] if keep else None
    while True:
        k1, loc = _rhs(micro, p, lnP, y)
        if keep:
            out.append((lnP, *y, loc))
        if stop_T is not None and y[2] > np.log(stop_T):
            return 0.0, out
        k2, _ = _rhs(micro, p, lnP + h / 2, y + h / 2 * k1)
        k3, _ = _rhs(micro, p, lnP + h / 2, y + h / 2 * k2)
        k4, _ = _rhs(micro, p, lnP + h, y + h * k3)
        yn = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        # adaptive step: keep dr/r and dM/M modest near the core
        if yn[0] <= rc or yn[1] <= Mc or not np.all(np.isfinite(yn)):
            if h > 1e-4 and np.all(np.isfinite(yn)):
                h /= 4
                continue
            # mismatch: positive if mass is left over at r_core (envelope too dense / Teff too high?)
            if yn[1] <= Mc:
                # ran out of mass before reaching r_core: report remaining radius
                return np.log(max(y[0], rc) / rc), out
            return -(y[1] - Mc) / max(p.M - Mc, 1e-3), out
        y, lnP = yn, lnP + h
        if lnP > np.log(1e19):
            return -(y[1] - Mc) / max(p.M - Mc, 1e-3), out


def build(p: EnvParams, Teff_range=(2400.0, 5500.0), tol=1e-4, verbose=False):
    """Find Teff such that the envelope fits the core; return Envelope with profile."""
    lo, hi = np.log(Teff_range[0]), np.log(Teff_range[1])
    flo, _ = integrate(p, np.exp(lo))
    fhi, _ = integrate(p, np.exp(hi))
    if np.sign(flo) == np.sign(fhi):
        raise RuntimeError(f"no bracket: f({Teff_range[0]})={flo:.3g}, f({Teff_range[1]})={fhi:.3g}")
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        fm, _ = integrate(p, np.exp(mid))
        if verbose:
            print(f"  Teff={np.exp(mid):8.2f}  f={fm:+.4g}")
        if np.sign(fm) == np.sign(flo):
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
        if hi - lo < tol:
            break
    Teff = float(np.exp(0.5 * (lo + hi)))
    return model_at(p, Teff)


def model_at(p: EnvParams, Teff: float, stop_T=3e7):
    """Profile for a given Teff (no fitting), integrated down to T=stop_T."""
    f, out = integrate(p, Teff, keep=True, stop_T=stop_T)
    prof = _pack(out)
    # photospheric radius at tau = 2/3
    R = float(np.interp(2 / 3, prof["tau"], prof["r"]))
    return Envelope(p=p, Teff=Teff, R=R, prof=prof, mismatch=f)


def _pack(out):
    # drop repeated points (step-size reductions re-append the current point)
    keep, last = [], -np.inf
    for o in out:
        if o[0] > last:
            keep.append(o)
            last = o[0]
    out = keep
    keys = ("lnP", "r", "Mr", "lnT", "tau")
    prof = {k: np.array([o[i] for o in out]) for i, k in enumerate(keys)}
    locs = [o[5] for o in out]
    for k in ("g", "geff", "Hp", "nabla", "nabla_rad", "nme", "vc", "U", "phi"):
        prof[k] = np.array([float(l[k]) for l in locs])
    for k in ("P", "rho", "T", "chiRho", "chiT", "Cv", "Cp", "Gamma1", "G3m1", "nabla_ad", "delta", "kappa", "kT", "krho", "mu", "beta"):
        prof[k] = np.array([float(l["st"][k]) for l in locs])
    return prof
