"""Population synthesis for the hovering-shell model.

Draws stars at given luminosity and metallicity, maps them to shell-model
parameters with explicit metallicity scalings, runs the shell model and labels
each star (lsp / short / quiet / wind).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import star
from .shell import ShellParams, classify, simulate


@dataclass
class PopConfig:
    u0: float = 0.55          # median post-shock speed at r=1 for L=L_REF [v_K]
    a_u: float = 0.30         # u_s ∝ L^a_u (pulsation amplitude grows with L)
    sig_u: float = 0.25       # star-to-star lognormal scatter of u_s
    gam0: float = 0.60        # dust Eddington factor at L=L_REF, M=M_REF, [M/H]=0
    b_z: float = 1.0          # gam_d ∝ Z^b_z (dust opacity ∝ metal content)
    tau_d0: float = 1.0       # dust growth time at solar Z [t_dyn]
    c_z: float = 1.0          # tau_d ∝ Z^-c_z
    gam_th0: float = 0.0      # optional non-dust support at solar Z
    d_z: float = 0.5          # gam_th ∝ Z^-d_z (weaker metal-line cooling at low Z)
    e_l: float = 0.0          # gam_th ∝ (L/M)^e_l (0: heating support independent of L)
    m_range: tuple = (0.9, 2.2)
    amp_det: float = 0.0      # detection threshold on the obscuration proxy
    shell_kw: dict = field(default_factory=dict)


def draw(L, mh, cfg: PopConfig, rng):
    L = np.asarray(L, float)
    mh = np.asarray(mh, float)
    n = L.size
    M = rng.uniform(*cfg.m_range, n)
    T = star.teff(L, M, mh)
    Z = 10.0 ** mh
    u_s = cfg.u0 * (L / star.L_REF) ** cfg.a_u * np.exp(cfg.sig_u * rng.standard_normal(n))
    lm = (L / M) / (star.L_REF / star.M_REF)
    gam_d = cfg.gam0 * Z ** cfg.b_z * lm
    gam_th = cfg.gam_th0 * Z ** (-cfg.d_z) * lm ** cfg.e_l
    tau_d = np.clip(cfg.tau_d0 * Z ** (-cfg.c_z), 0.05, 50.0)
    r_c = star.r_cond(T)
    P = np.full(n, star.p_puls_in_tdyn())
    return dict(M=M, T=T, Z=Z, u_s=u_s, gam_d=gam_d, gam_th=gam_th, tau_d=tau_d, r_c=r_c, P=P)


def run(L, mh, cfg: PopConfig | None = None, seed=0, t_total=600.0, dt=0.01):
    cfg = cfg or PopConfig()
    rng = np.random.default_rng(seed)
    d = draw(L, mh, cfg, rng)
    p = ShellParams(P=d["P"], u_s=d["u_s"], gam_d=d["gam_d"], r_c=d["r_c"],
                    tau_d=d["tau_d"], gam_th=d["gam_th"], **cfg.shell_kw)
    res = simulate(p, t_total=t_total, dt=dt, seed=seed + 1)
    lab, ratio = classify(res, d["P"])
    # obscuration proxy: dust column ∝ Z * f / r^2 (shell mass fixed)
    amp = d["Z"] * (res.tau_max - res.tau_min)
    amp = np.where(np.isfinite(amp), amp, 0.0)
    lsp = (lab == "lsp") & (amp > cfg.amp_det)
    d.update(label=lab, ratio=ratio, amp=amp, lsp=lsp, L=np.asarray(L, float),
             mh=np.asarray(mh, float), res=res)
    return d
