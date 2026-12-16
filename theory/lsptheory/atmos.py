"""Cooling time of the thin upper layers of real model atmospheres (MARCS).

Task A2 of the thermostat model (docs/stage3_mixed_report.md, PR #12):
the model's regime parameter is x = omega * t_c, the cooling time of the
"thermostat" layer in units of the LSP period / 2 pi.  PR #12 assumed
x ~ 1 near the RGB tip.  Here t_c is computed from MARCS 2016 models (the
APOGEE grid on data.sdss.org; Gustafsson+2008), depth by depth.

Cooling of a temperature perturbation of vertical wavelength l (Spiegel 1957):
    1/t_c = (16 sigma kappa_P T^3 / c_v) * [1 - y arccot(y)],   y = kappa rho l / 2 pi
  * optically thin (y << 1): t_thin = c_v / (16 sigma kappa_P T^3), set by the
    Planck-mean ABSORPTION kappa_P of the coolant;
  * optically thick (y >> 1): t_c -> 3 y^2 t_thin (photon diffusion).
Coolant here = H- only (bound-free John 1988 + free-free John 1988), computed
from the H- and H I partial pressures and Pe that the MARCS model lists.
Molecular/atomic LINES (H2O, TiO, CO, metal lines) cool the thin gas faster,
so x(H- only) is an UPPER BOUND on x in the thin layer.  For y the diffusive
opacity is the model's Rosseland mean (lines included).
"""
from __future__ import annotations

from pathlib import Path
import gzip
import re
import subprocess

import numpy as np

SAS = "https://data.sdss.org/sas/dr17/apogee/spectro/speclib/atmos/marcs/MARCS_v3_2016"
K_B = 1.380649e-16
H_P = 6.62607e-27
C_L = 2.99792458e10
SIG = 5.670374e-5
M_U = 1.66054e-24
G_SUN = 2.7398e4


def fname(teff, logg, mh, alpha=0.0):
    return (f"s{int(teff)}_g{logg:+.1f}_m1.0_t02_x3_z{mh:+.2f}_a{alpha:+.2f}_c+0.00_n+0.00_o{alpha:+.2f}"
            f"_r+0.00_s+0.00.mod")


def fetch(root: Path, teff, logg, mh, alpha=0.0):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    f = root / fname(teff, logg, mh, alpha)
    if not f.exists():
        url = f"{SAS}/mod_z{mh:+.2f}/{fname(teff, logg, mh, alpha)}".replace("+", "%2B")
        subprocess.run(["curl", "-sf", "-o", str(f), url], check=False)
    return f if f.exists() and f.stat().st_size > 0 else None


def read_mod(path):
    """Parse a MARCS .mod file -> dict of depth arrays (cgs)."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = fh.read().splitlines()
    hdr = {}
    for ln in lines[:12]:
        if "Teff" in ln:
            hdr["teff"] = float(ln.split()[0])
        if "Surface gravity" in ln:
            hdr["g"] = float(ln.split()[0])
        if "Radius" in ln:
            hdr["R"] = float(ln.split()[0])
        if "Metallicity" in ln:
            hdr["mh"] = float(ln.split()[0])
    nd = int(next(ln for ln in lines if "Number of depth points" in ln).split()[0])
    i1 = next(i for i, ln in enumerate(lines) if ln.strip().startswith("k lgTauR  lgTau5"))
    a = np.array([[float(v) for v in lines[i1 + 1 + k].split()] for k in range(nd)])
    i2 = next(i for i, ln in enumerate(lines) if ln.strip().startswith("k lgTauR    KappaRoss"))
    b = np.array([[float(v) for v in lines[i2 + 1 + k].split()] for k in range(nd)])
    i3 = next(i for i, ln in enumerate(lines) if re.match(r"\s*k\s+lgPgas\s+H I", ln))
    c = np.array([[float(v) for v in lines[i3 + 1 + k].split()] for k in range(nd)])
    return dict(hdr=hdr, lgtauR=a[:, 1], depth=a[:, 3], T=a[:, 4], Pe=a[:, 5], Pg=a[:, 6],
                kR=b[:, 2], rho=b[:, 3], mu=b[:, 4], rhox=b[:, 7],
                pHI=10 ** c[:, 2], pHm=10 ** c[:, 3], pH2=10 ** c[:, 4], pH2O=10 ** c[:, 6])


# ---------------------------------------------------------------- H- opacity (John 1988)
_CBF = np.array([152.519, 49.534, -118.858, 92.536, -34.194, 4.982])
_LAM0 = 1.6419
_FF = np.array([  # A, B, C, D, E, F for n = 1..6, lambda > 0.3645 micron
    [0, 0, 0, 0, 0, 0],
    [2483.346, 285.827, -2054.291, 2827.776, -1341.537, 208.952],
    [-3449.889, -1158.382, 8746.523, -11485.632, 5303.609, -812.939],
    [2200.040, 2427.719, -13651.105, 16755.524, -7510.494, 1132.738],
    [-696.271, -1841.400, 8624.970, -10051.530, 4400.067, -655.020],
    [88.283, 444.517, -1863.864, 2095.288, -901.788, 132.985]])


def sigma_bf(lam_um):
    lam = np.asarray(lam_um, float)
    s = np.zeros_like(lam)
    m = (lam > 0.125) & (lam < _LAM0)
    u = 1 / lam[m] - 1 / _LAM0
    f = sum(_CBF[n] * u ** (n / 2) for n in range(6))
    s[m] = 1e-18 * lam[m] ** 3 * u ** 1.5 * f
    return s  # cm^2 per H- ion


def kff(lam_um, T):
    """free-free per H atom per unit electron pressure [cm^4/dyn], stimulated emission included."""
    lam = np.asarray(lam_um, float)[None, :]
    th = (5040.0 / np.asarray(T, float))[:, None]
    tot = 0.0
    for n in range(6):
        A, B, C, D, E, F = _FF[n]
        tot = tot + th ** ((n + 2) / 2) * (lam**2 * A + B + C / lam + D / lam**2 + E / lam**3 + F / lam**4)
    return 1e-29 * tot


_LAM = np.geomspace(0.25, 60.0, 600)        # micron


def planck_mean_hminus(m):
    """Planck-mean H- absorption per gram, kappa_P [cm^2/g], at each depth."""
    T = m["T"][:, None]
    lam = _LAM[None, :]
    nu = C_L / (lam * 1e-4)
    hnu_kt = H_P * nu / (K_B * T)
    nHm = (m["pHm"] / (K_B * m["T"]))[:, None]
    nHI = (m["pHI"] / (K_B * m["T"]))[:, None]
    a_bf = sigma_bf(_LAM)[None, :] * nHm * (1 - np.exp(-hnu_kt))
    a_ff = kff(_LAM, m["T"]) * m["Pe"][:, None] * nHI
    alpha = a_bf + a_ff                                     # cm^-1
    B = 2 * H_P * nu**3 / C_L**2 / np.expm1(hnu_kt)
    w = B * nu                                              # integrate in ln nu
    lnnu = np.log(nu[0])
    num = -np.trapezoid(alpha * w, lnnu, axis=1)
    den = -np.trapezoid(w, lnnu, axis=1)
    return num / den / m["rho"]


def cooling(m, omega, l_over_H=2 * np.pi):
    """Cooling times and x = omega t_c at each depth.

    l_over_H: vertical wavelength of the perturbation in pressure scale heights."""
    kP = planck_mean_hminus(m)
    cv = 1.5 * K_B / (m["mu"] * M_U)            # translational; H2/H- internal dof ignored (factor <~1.7)
    t_thin = cv / (16 * SIG * kP * m["T"] ** 3)
    Hp = m["Pg"] / (m["rho"] * m["hdr"]["g"])
    y = m["kR"] * m["rho"] * l_over_H * Hp / (2 * np.pi)
    bracket = 1 - y * (np.pi / 2 - np.arctan(y))  # 1 - y arccot(y)
    bracket = np.where(y > 1e3, 1 / (3 * y**2), bracket)
    t_c = t_thin / bracket
    return dict(kP=kP, cv=cv, t_thin=t_thin, y=y, t_c=t_c, x_thin=omega * t_thin, x=omega * t_c, Hp=Hp)
