"""Hovering-shell model: a gas shell kicked by pulsation shocks and partly
supported by radiation pressure on dust.

Dimensionless units: radius in stellar radii R*, time in t_dyn = sqrt(R*^3/GM),
velocity in v_K = sqrt(GM/R*).  Gravity is (1 - Gamma)/r^2 with
Gamma = gam_d * f_dust + gam_th.

State per star: r (shell position), v (velocity), f (dust fraction, 0..1).
The shell mass only scales the optical depth and is kept fixed.

Physics in one paragraph
------------------------
Each pulsation cycle a shock leaves the photosphere.  If the shell is inside the
kick zone (r < r_kz) it is set moving at the post-shock speed u_s * r^-alpha (if slower).  A shell that
lands on the photosphere stays there until the next shock (inelastic bounce,
the 'bouncing ball on a vibrating table').  Beyond the condensation radius r_c
dust grows on a time scale tau_d and radiation pressure lowers the effective
gravity by gam_d * f.  If gam_d >= 1 the shell is blown away (a dust-driven
wind, no recurrence).  If 0 < gam_d < 1 the shell 'hovers' at several R* for
many pulsation cycles and then falls back: one LSP cycle.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class ShellParams:
    P: np.ndarray        # pulsation period [t_dyn]
    u_s: np.ndarray      # shock kick at r=1 [v_K]
    gam_d: np.ndarray    # dust Eddington factor at full condensation
    r_c: np.ndarray      # condensation radius [R*]
    tau_d: np.ndarray    # dust growth time [t_dyn]
    gam_th: np.ndarray   # non-dust (thermal/chromospheric) support, everywhere
    sigma_u: float = 0.3     # fractional scatter of shock strength (semiregularity)
    sigma_t: float = 0.05    # fractional jitter of shock timing
    r_kz: float = 2.0        # shocks act only inside this radius
    alpha: float = 0.5       # post-shock speed decays as r^-alpha
    tau_evap: float = 0.3    # dust evaporation time inside r_c [t_dyn]
    r_esc: float = 20.0      # escape radius
    tau_drag: float = 10.0   # linear drag against the (static) levitated gas [t_dyn]

    @property
    def n(self):
        return np.size(self.P)


@dataclass
class ShellResult:
    cross_times: list        # per star: times of upward crossings of r_c
    n_escape: np.ndarray
    tau_min: np.ndarray      # min/max of dust optical-depth proxy after burn-in
    tau_max: np.ndarray
    r_max: np.ndarray
    longest_above: np.ndarray  # longest continuous stay beyond r_c [t_dyn]
    f_max: np.ndarray          # max dust fraction reached
    v_min: np.ndarray          # min/max shell velocity after burn-in [v_K]
    v_max: np.ndarray
    t_total: float
    t_burn: float

    def intervals(self, i):
        t = np.asarray(self.cross_times[i])
        return np.diff(t)


def simulate(p: ShellParams, t_total=800.0, t_burn=80.0, dt=0.01, seed=0,
             max_events=4000) -> ShellResult:
    rng = np.random.default_rng(seed)
    n = p.n
    P = np.broadcast_to(np.asarray(p.P, float), (n,)).copy()
    u_s = np.broadcast_to(np.asarray(p.u_s, float), (n,)).copy()
    gam_d = np.broadcast_to(np.asarray(p.gam_d, float), (n,)).copy()
    r_c = np.broadcast_to(np.asarray(p.r_c, float), (n,)).copy()
    tau_d = np.broadcast_to(np.asarray(p.tau_d, float), (n,)).copy()
    gam_th = np.minimum(np.broadcast_to(np.asarray(p.gam_th, float), (n,)), 0.95)

    r = np.ones(n)
    v = np.zeros(n)
    f = np.zeros(n)
    t_next = rng.uniform(0, 1, n) * P
    above = np.zeros(n, bool)
    cross = np.full((n, max_events), np.nan)
    ncross = np.zeros(n, int)
    nesc = np.zeros(n, int)
    tmin = np.full(n, np.inf)
    tmax = np.full(n, -np.inf)
    rmax = np.ones(n)
    t_up = np.zeros(n)
    longest = np.zeros(n)
    fmax = np.zeros(n)
    vmin = np.zeros(n)
    vmax = np.zeros(n)

    nstep = int(t_total / dt)
    for k in range(nstep):
        t = k * dt
        # shocks
        hit = t >= t_next
        if hit.any():
            idx = np.nonzero(hit)[0]
            inside = r[idx] < p.r_kz
            j = idx[inside]
            amp = u_s[j] * np.exp(p.sigma_u * rng.standard_normal(j.size) - 0.5 * p.sigma_u**2)
            # post-shock gas moves at the post-shock speed; a parcel already
            # moving faster is overtaken without gaining (no Fermi pumping)
            v[j] = np.maximum(v[j], amp * r[j] ** (-p.alpha))
            t_next[idx] += P[idx] * (1 + p.sigma_t * rng.standard_normal(idx.size))
        # dynamics (semi-implicit Euler)
        gam = gam_d * f + gam_th
        v += (-(1.0 - gam) / r**2 - v / p.tau_drag) * dt
        r += v * dt
        # landing
        low = r < 1.0
        r[low] = 1.0
        v[low] = np.maximum(v[low], 0.0)
        # dust
        out = r > r_c
        f[out] += dt * (1 - f[out]) / tau_d[out]
        f[~out] -= dt * f[~out] / p.tau_evap
        # crossing events
        newup = out & ~above
        if newup.any():
            ii = np.nonzero(newup)[0]
            ok = ncross[ii] < max_events
            ii = ii[ok]
            cross[ii, ncross[ii]] = t
            ncross[ii] += 1
            t_up[np.nonzero(newup)[0]] = t
        if t > t_burn:
            stay = np.where(out, t - np.maximum(t_up, t_burn), 0.0)
            np.maximum(longest, stay, out=longest)
        above = out
        # escape -> start a new shell
        esc = r > p.r_esc
        if esc.any():
            if t > t_burn:
                nesc[esc] += 1
            r[esc] = 1.0
            v[esc] = 0.0
            f[esc] = 0.0
            above[esc] = False
        if t > t_burn:
            tau = f / r**2
            np.minimum(tmin, tau, out=tmin)
            np.maximum(tmax, tau, out=tmax)
            np.maximum(rmax, r, out=rmax)
            np.maximum(fmax, f, out=fmax)
            np.minimum(vmin, v, out=vmin)
            np.maximum(vmax, v, out=vmax)
    cross_times = []
    for i in range(n):
        c = cross[i, :ncross[i]]
        cross_times.append(c[c > t_burn])
    return ShellResult(cross_times, nesc, tmin, tmax, rmax, longest, fmax, vmin, vmax, t_total, t_burn)


def classify(res: ShellResult, P, min_ratio=2.5, min_cycles=3):
    """Return (label, ratio) arrays.

    labels: 'wind'  shells escape or never come back (dust-driven outflow)
            'quiet' shell never reaches the dust zone (no dusty cycle)
            'short' dusty cycles but locked to 1-2 pulsation periods
            'lsp'   recurrent bound dusty excursions lasting >= min_ratio * P
    ratio: mean cycle length / P (nan if undefined)
    """
    n = len(res.cross_times)
    P = np.broadcast_to(np.asarray(P, float), (n,))
    labels = np.empty(n, dtype=object)
    ratio = np.full(n, np.nan)
    for i in range(n):
        c = res.cross_times[i]
        ncyc = len(c)
        stuck = res.longest_above[i] > 0.4 * (res.t_total - res.t_burn)
        if stuck or res.n_escape[i] >= max(2, 0.5 * ncyc):
            labels[i] = "wind"
            continue
        if ncyc < min_cycles:
            labels[i] = "quiet"
            continue
        ratio[i] = np.mean(np.diff(c)) / P[i]
        labels[i] = "lsp" if ratio[i] >= min_ratio else "short"
    return labels, ratio
