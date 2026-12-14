"""Thermal non-equilibrium (TNE) cycle of a red giant's upper atmosphere.

Two variables per star, in the spirit of solar 'coronal rain' TNE cycles but at
red-giant temperatures, with CO cooling providing the thermal bifurcation
(Ayres 1981 'COmosphere' instability):

  theta = T / 3000 K   temperature of the gas layer above the photosphere (fast)
  N                    column of gas held in that layer (slow, arbitrary units)

  d theta/dt = [ 1 - (N/theta) * Lambda(theta, Z) / q ] / tau_th
  d N/dt     = S - N / tau_d(theta)

Lambda = a_H exp(-th_H/theta) [Z^e_z + b exp(-th_i/theta)]   H- cooling; its
                                                    electrons come from metals when cool
       + Z a_CO exp(-th_e/theta) f_mol(theta)       CO (molecular) cooling, ∝ Z
n ∝ N/theta (scale height ∝ T), so per-particle cooling ∝ N Lambda / theta.
Warm gas is held up (tau_d = tau_hot); cool gas loses pressure support and
drains (tau_d = tau_cool).

The equilibrium curve N_eq(theta) = q theta / Lambda is S-shaped when CO cooling
matters: a hot branch (exists for N < N_max) and a cool, molecular branch
(exists for N > N_min).  Gas piles up on the hot branch until N > N_max, the
layer collapses onto the cool branch (thermal runaway), drains until N < N_min,
and is re-heated: a relaxation oscillation = one LSP cycle.

Pulsation enters as random kicks to theta and N once per pulsation period with
fractional size sigma (∝ pulsation amplitude): small for SRVs, large for Miras.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

T0 = 3000.0


@dataclass
class TNEParams:
    a_H: float = 1.0
    th_H: float = 4.0
    # H- cooling needs free electrons.  Below ~5000 K they come from easily
    # ionised metals (Na, K, Mg, Fe): n_e ∝ Z^e_z (Saha, e_z ~ 0.5).  Above that,
    # hydrogen itself supplies them (b_ion * exp(-th_i/theta)).  e_z = 0 recovers
    # the first (Z-free) version.
    e_z: float = 0.5
    # optional Z-free trigger: hydrogen-recombination cooling bump near th_r (~6000 K)
    a_R: float = 0.0
    th_r: float = 1.8
    w_r: float = 0.2
    # smooth metal-line cooling (Ca II, Mg II, Fe II): ∝ Z, no bump -> it fills in
    # the hydrogen bump and removes the instability at high Z (the 'brake')
    a_M: float = 0.0
    th_M: float = 2.0
    b_ion: float = 7.0e6   # equals the solar-metal electron supply at ~5000 K
    th_i: float = 26.3     # 13.6 eV / (2 k * 3000 K): Saha for hydrogen
    a_CO: float = 2.5
    th_e: float = 1.0
    th_d: float = 1.0     # CO dissociation temperature / T0
    w_d: float = 0.08
    tau_th: float = 0.05  # thermal time [t_dyn]
    tau_hot: float = 25.0
    tau_cool: float = 0.5
    th_s: float = 1.2     # support switch temperature / T0
    w_s: float = 0.05
    th_event: float | None = None  # collapse is counted when theta drops below this (default th_d)


def cooling(theta, Z, p: TNEParams):
    theta = np.asarray(theta, float)
    fmol = 1.0 / (1.0 + np.exp((theta - p.th_d) / p.w_d))
    electrons = np.asarray(Z, float) ** p.e_z + p.b_ion * np.exp(-p.th_i / theta)
    hrec = p.a_R * np.exp(-(((theta - p.th_r) / p.w_r) ** 2))
    return (p.a_H * np.exp(-p.th_H / theta) * electrons
            + Z * p.a_CO * np.exp(-p.th_e / theta) * fmol + hrec
            + Z * p.a_M * np.exp(-p.th_M / theta))


def n_eq(theta, Z, q, p: TNEParams):
    return q * theta / cooling(theta, Z, p)


def turning_points(Z, q, p: TNEParams, th=None):
    """(N_min of cool branch, N_max of hot branch); nan if not S-shaped."""
    th = np.linspace(0.3, 3.5, 4000) if th is None else th
    N = n_eq(th, Z, q, p)
    s = np.sign(np.diff(N))
    ch = np.nonzero(np.diff(s))[0] + 1
    if len(ch) < 2:
        return np.nan, np.nan
    return float(N[ch[0]]), float(N[ch[1]])


def tau_drain(theta, p: TNEParams):
    x = 1.0 / (1.0 + np.exp(-(theta - p.th_s) / p.w_s))
    return p.tau_cool + (p.tau_hot - p.tau_cool) * x


@dataclass
class TNEResult:
    t_cool: list          # times of hot -> cool collapses (after burn-in)
    theta_min: np.ndarray
    theta_max: np.ndarray
    N_min: np.ndarray
    N_max: np.ndarray
    frac_cool: np.ndarray  # fraction of time on the cool branch
    vN_max: np.ndarray     # max |dN/dt| / N  (drain / fill rate)

    def intervals(self, i):
        return np.diff(np.asarray(self.t_cool[i]))


def simulate(Z, q, S, P, sigma, p: TNEParams | None = None, t_total=1500.0, t_burn=150.0,
             dt=0.005, seed=0, max_events=2000):
    p = p or TNEParams()
    rng = np.random.default_rng(seed)
    Z, q, S, P, sigma = (np.atleast_1d(np.asarray(x, float)) for x in (Z, q, S, P, sigma))
    n = max(x.size for x in (Z, q, S, P, sigma))
    Z, q, S, P, sigma = (np.broadcast_to(x, (n,)).copy() for x in (Z, q, S, P, sigma))
    th = np.full(n, 2.0)
    N = 0.5 * S * p.tau_hot
    t_next = rng.uniform(0, 1, n) * P
    th_ev = p.th_d if p.th_event is None else p.th_event
    hot = th > th_ev
    ev = np.full((n, max_events), np.nan)
    nev = np.zeros(n, int)
    thmin = np.full(n, np.inf); thmax = np.zeros(n)
    Nmin = np.full(n, np.inf); Nmax = np.zeros(n)
    ncool = np.zeros(n); nrec = 0
    vmax = np.zeros(n)
    for k in range(int(t_total / dt)):
        t = k * dt
        kick = t >= t_next
        if kick.any():
            i = np.nonzero(kick)[0]
            th[i] *= np.exp(sigma[i] * rng.standard_normal(i.size))
            N[i] *= np.exp(0.5 * sigma[i] * rng.standard_normal(i.size))
            t_next[i] += P[i]
        lam = cooling(th, Z, p)
        dth = (1.0 - N / th * lam / q) / p.tau_th   # thermal time measured against heating
        th = np.clip(th + dth * dt, 0.2, 5.0)
        dN = S - N / tau_drain(th, p)
        N = np.maximum(N + dN * dt, 1e-6)
        now_hot = th > th_ev
        down = hot & ~now_hot
        if t > t_burn:
            if down.any():
                i = np.nonzero(down)[0]
                i = i[nev[i] < max_events]
                ev[i, nev[i]] = t
                nev[i] += 1
            np.minimum(thmin, th, out=thmin); np.maximum(thmax, th, out=thmax)
            np.minimum(Nmin, N, out=Nmin); np.maximum(Nmax, N, out=Nmax)
            ncool += th < p.th_d; nrec += 1
            np.maximum(vmax, np.abs(dN) / N, out=vmax)
        hot = now_hot
    t_cool = [ev[i, :nev[i]] for i in range(n)]
    return TNEResult(t_cool, thmin, thmax, Nmin, Nmax, ncool / max(nrec, 1), vmax)


def classify(res: TNEResult, P, min_cycles=5, min_ratio=3.0, max_cv=0.3):
    """'lsp' = recurrent coherent collapses with cycle >= min_ratio * P;
    'hot' / 'cool' = stuck on one branch; 'erratic' = cycles but incoherent
    (cycle-length scatter > max_cv) or locked to the pulsation."""
    n = len(res.t_cool)
    P = np.broadcast_to(np.asarray(P, float), (n,))
    lab = np.empty(n, dtype=object)
    ratio = np.full(n, np.nan)
    cv = np.full(n, np.nan)
    for i in range(n):
        c = res.t_cool[i]
        if len(c) < min_cycles:
            lab[i] = "cool" if res.frac_cool[i] > 0.5 else "hot"
            continue
        iv = np.diff(c)
        ratio[i] = iv.mean() / P[i]
        cv[i] = iv.std() / iv.mean()
        lab[i] = "lsp" if (ratio[i] >= min_ratio and cv[i] <= max_cv) else "erratic"
    return lab, ratio, cv


def two_stage(**kw) -> TNEParams:
    """Two-stage version (2026-12-14, after the globular-cluster test).

    Trigger: hydrogen-recombination cooling bump near 5400-6000 K (Z-free), so
    the cycle exists at any metallicity.  Brake: smooth metal-line cooling
    (Ca II, Mg II, Fe II; ∝ Z) fills in the bump, narrowing the bistable range,
    so cycles get smaller, shorter and easier to scramble at high Z.  Warm gas
    below ~5700 K loses support and drains; hot ionised gas is held up long.
    """
    base = dict(a_R=4.0, a_CO=100.0, a_M=10.0, th_s=1.9, w_s=0.05, th_event=1.9,
                tau_hot=200.0, tau_cool=2.0)
    base.update(kw)
    return TNEParams(**base)
