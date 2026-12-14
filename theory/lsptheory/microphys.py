"""Opacity and equation of state for red-giant envelope models.

Uses the tables shipped with MESA r12778 (LGPL data, not committed here):
  * Rosseland opacities: OPAL (gs98 mixture, logT>=3.75) blended with
    Ferguson et al. 2005 low-T molecular/grain opacities (logT<=4.5), X=0.7.
  * Gas EOS: MESA eosDT "no-rad" tables (OPAL/SCVH blend) for Z=0, 0.02 and
    X=0.6, 0.8; radiation is added analytically.

Run ``python theory/scripts/fetch_mesa_tables.py`` once; it downloads the MESA
release zip from SourceForge and writes a compact ``.npz`` cache to
``$LSP_MESA_CACHE`` (default ``~/.cache/lsp_mesa``).
"""
from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

A_RAD = 7.5657e-15
CACHE = Path(os.environ.get("LSP_MESA_CACHE", Path.home() / ".cache" / "lsp_mesa"))
KAP_Z = [0.0, 0.0001, 0.0003, 0.001, 0.002, 0.004, 0.01, 0.02, 0.03, 0.04]


# --------------------------------------------------------------------------
# table parsing (used by the fetch script)
# --------------------------------------------------------------------------
def parse_kap_table(path):
    lines = Path(path).read_text().splitlines()
    hdr = lines[2].split()
    nR, nT = int(hdr[4]), int(hdr[7])
    logR = np.array(lines[5].split(), float)
    assert len(logR) == nR
    rows = [np.array(l.split(), float) for l in lines[7:7 + nT]]
    logT = np.array([r[0] for r in rows])
    logk = np.array([r[1:] for r in rows])
    return logT, logR, logk


def parse_eos_table(path):
    """Return logT, logQ grids and dict of 2-D arrays [iT, iQ]."""
    lines = Path(path).read_text().splitlines()
    h = lines[1].split()
    nT, nQ = int(h[3]), int(h[7])
    logT = float(h[4]) + float(h[6]) * np.arange(nT)
    logQ = float(h[8]) + float(h[10]) * np.arange(nQ)
    cols = lines[6].split()[1:]
    data = np.full((len(cols), nT, nQ), np.nan)
    i = 2
    for iq in range(nQ):
        while "logQ" not in lines[i]:
            i += 1
        i += 4  # 'logQ = ...' line, value, blank, header
        block = np.array([l.split() for l in lines[i:i + nT]], float)
        data[:, :, iq] = block[:, 1:].T
        i += nT
    return logT, logQ, {c: data[k] for k, c in enumerate(cols)}


# --------------------------------------------------------------------------
# opacity
# --------------------------------------------------------------------------
class Opacity:
    """log10 kappa(logRho, logT) with derivatives, for X=0.7 and given Z."""

    BLEND = (3.80, 3.95)  # logT range where lowT and OPAL are blended

    def __init__(self, Z, scale_lowT=1.0):
        d = np.load(CACHE / "kap.npz")
        zs = np.array(KAP_Z)
        self.Z = Z
        self.lnscale = np.log10(scale_lowT)
        self.spl = {}
        for kind in ("hi", "lo"):
            # interpolate log kappa linearly in Z (tables are on a Z grid)
            j = np.searchsorted(zs, Z)
            j = min(max(j, 1), len(zs) - 1)
            z0, z1 = zs[j - 1], zs[j]
            w = (Z - z0) / (z1 - z0)
            k0, k1 = d[f"{kind}_k_{j-1}"], d[f"{kind}_k_{j}"]
            k = (1 - w) * k0 + w * k1
            self.spl[kind] = RectBivariateSpline(d[f"{kind}_T"], d[f"{kind}_R"], k, kx=3, ky=3)
            setattr(self, f"{kind}_Rlim", (d[f"{kind}_R"][0], d[f"{kind}_R"][-1]))
            setattr(self, f"{kind}_Tlim", (d[f"{kind}_T"][0], d[f"{kind}_T"][-1]))

    def _eval(self, kind, lT, lR):
        lo, hi = getattr(self, f"{kind}_Rlim")
        tlo, thi = getattr(self, f"{kind}_Tlim")
        lR = np.clip(lR, lo, hi)
        lT = np.clip(lT, tlo, thi)
        s = self.spl[kind]
        return (s(lT, lR, grid=False), s(lT, lR, dx=1, grid=False), s(lT, lR, dy=1, grid=False))

    def __call__(self, logrho, logT):
        """Return log10 kappa, dlnk/dlnT|rho, dlnk/dlnrho|T."""
        logrho, logT = np.broadcast_arrays(np.asarray(logrho, float), np.asarray(logT, float))
        lR = logrho - 3 * logT + 18
        kh, kh_T, kh_R = self._eval("hi", logT, lR)
        kl, kl_T, kl_R = self._eval("lo", logT, lR)
        kl = kl + self.lnscale
        a, b = self.BLEND
        w = np.clip((logT - a) / (b - a), 0, 1)
        w = 0.5 - 0.5 * np.cos(np.pi * w)  # smooth blend: 0 -> lowT, 1 -> OPAL
        dw = np.where((logT > a) & (logT < b), 0.5 * np.pi / (b - a) * np.sin(np.pi * (logT - a) / (b - a)), 0.0)
        lk = (1 - w) * kl + w * kh
        dT_R = (1 - w) * kl_T + w * kh_T + dw * (kh - kl)   # d logk / d logT at fixed logR
        d_R = (1 - w) * kl_R + w * kh_R
        k_rho = d_R
        k_T = dT_R - 3 * d_R
        return lk, k_T, k_rho


# --------------------------------------------------------------------------
# equation of state
# --------------------------------------------------------------------------
class EOS:
    """Gas (table) + radiation EOS for X=0.7 and given Z (0<=Z<=0.02 interp)."""

    COLS = ("logPgas", "logE", "chiRho", "chiT", "Cv", "mu")

    def __init__(self, Z, X=0.7):
        d = np.load(CACHE / "eos.npz")
        self.lT, self.lQ = d["logT"], d["logQ"]
        wz = np.clip(Z / 0.02, 0, 1)
        wx = (X - 0.6) / 0.2
        self.spl = {}
        for c in self.COLS:
            a = ((1 - wz) * ((1 - wx) * d[f"z0x6_{c}"] + wx * d[f"z0x8_{c}"])
                 + wz * ((1 - wx) * d[f"z2x6_{c}"] + wx * d[f"z2x8_{c}"]))
            self.spl[c] = RectBivariateSpline(self.lT, self.lQ, a, kx=3, ky=3)

    def __call__(self, logrho, logT):
        logrho, logT = np.broadcast_arrays(np.asarray(logrho, float), np.asarray(logT, float))
        lQ = np.clip(logrho - 2 * logT + 12, self.lQ[0], self.lQ[-1])
        lT = np.clip(logT, self.lT[0], self.lT[-1])
        g = {c: self.spl[c](lT, lQ, grid=False) for c in self.COLS}
        rho, T = 10 ** logrho, 10 ** logT
        Pg = 10 ** g["logPgas"]
        Pr = A_RAD * T ** 4 / 3
        P = Pg + Pr
        beta = Pg / P
        chiRho = beta * g["chiRho"]
        chiT = beta * g["chiT"] + 4 * (1 - beta)
        Cv = g["Cv"] + 4 * A_RAD * T ** 3 / rho
        G3m1 = P * chiT / (rho * T * Cv)
        G1 = chiT * G3m1 + chiRho
        nabla_ad = G3m1 / G1
        Cp = Cv * G1 / chiRho
        return dict(P=P, rho=rho, T=T, chiRho=chiRho, chiT=chiT, Cv=Cv, Cp=Cp,
                    Gamma1=G1, G3m1=G3m1, nabla_ad=nabla_ad, delta=chiT / chiRho,
                    mu=g["mu"], beta=beta)

    def rho_from_PT(self, P, logT, guess=None):
        """Invert P(rho, T) by Newton iteration in log rho."""
        P, logT = np.broadcast_arrays(np.asarray(P, float), np.asarray(logT, float))
        T = 10 ** logT
        if guess is None:
            guess = np.log10(np.maximum(P - A_RAD * T ** 4 / 3, 1e-30) * 0.62 * 1.6605e-24 / (1.380649e-16 * T))
        lr = np.array(guess, float)
        for _ in range(40):
            e = self(lr, logT)
            f = np.log(e["P"]) - np.log(P)
            dl = -f / (e["chiRho"] * np.log(10))
            dl = np.clip(dl, -1.0, 1.0)
            lr = lr + dl
            if np.all(np.abs(dl) < 1e-10):
                break
        return lr
