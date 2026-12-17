"""Linear non-adiabatic non-radial oscillations of a red-giant envelope.

Eulerian perturbations ~ exp(lambda t) Y_lm on a static envelope (envelope.py):

    lambda xi_r            = u_r
    lambda rho'/rho        = -(1/(rho r^2)) d(r^2 rho u_r)/dr + l(l+1) u_h / r
    lambda rho u_r         = -dp'/dr - g rho'            (+ 4 pi G rho^2 xi_r for l=0)
    lambda rho u_h         = -p'/r
    lambda rho T s'        = -rho T u_r ds/dr - div(F_rad)' - div(F_conv)'

Cowling approximation for l>0.  Radiative flux in the diffusion approximation
including horizontal diffusion.  Convection is "frozen" in one of three ways
(the treatment is itself one of the uncertainties we test):

  'saio'   Lagrangian delta(div F_conv) = 0   (Saio & Cox 1980; Saio+2015)
  'dLc'    Lagrangian delta L_conv = 0 (radial convective luminosity frozen)
  'euler'  Eulerian (div F_conv)' = 0

Chebyshev collocation in ln P between tau_top and an inner boundary inside the
convective envelope; the generalized eigenproblem A x = lambda B x is solved
densely.  lambda is in units of 1/t_dyn, t_dyn = sqrt(R^3/GM), so
omega_r = Im(lambda) is the normalized frequency used by Saio+2015, and
the period is P = 2 pi t_dyn / omega_r.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eig

from .envelope import G, LSUN, MSUN, RSUN, Envelope
from . import microphys as mp

C_LIGHT = 2.99792458e10


def cheb(N):
    """Chebyshev differentiation matrix and nodes on [-1, 1] (Trefethen)."""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return D, x


@dataclass
class Mode:
    lam: complex
    omega_r: float      # oscillation frequency [1/t_dyn]
    eta: float          # growth rate [1/t_dyn]
    period_days: float
    nodes: int
    peak_logT: float
    xi: np.ndarray
    logT: np.ndarray
    dT_T: np.ndarray


class Operator:
    def __init__(self, env: Envelope, l=1, N=160, logT_in=5.6, conv="saio", lnP_top=None, kscale=1.0, stretch=6.0,
                 tdc_Xmax=1e3, tdc_tscale=1.0, tdc_alpha=None, tdc_nonlocal=0.0, tdc_pt=False, tdc_dnad=False):
        self.env, self.l, self.N, self.conv = env, l, N, conv
        pr = env.prof
        p = env.p
        lnP = pr["lnP"]
        top = lnP[0] if lnP_top is None else lnP_top
        ibot = np.searchsorted(pr["lnT"], np.log(10 ** logT_in))
        bot = lnP[min(ibot, len(lnP) - 1)]
        D, x = cheb(N)
        self.x = x
        # coordinate q = lnP + stretch*lnT (concentrates nodes where T rises steeply,
        # i.e. the superadiabatic H-ionization layer); x=+1 -> top, x=-1 -> bottom
        q_prof = lnP + stretch * pr["lnT"]
        qs = CubicSpline(lnP, q_prof)
        qt, qb = qs(top), qs(bot)
        qn = qt + (1 - x) / 2 * (qb - qt)
        lnPn = np.interp(qn, q_prof, lnP)
        for _ in range(5):  # Newton polish of the inversion
            lnPn = lnPn - (qs(lnPn) - qn) / qs(lnPn, 1)
        dxdlnP = -2 / (qb - qt) * qs(lnPn, 1)
        self.lnP = lnPn
        sp = lambda k: CubicSpline(lnP, pr[k])(lnPn)  # noqa: E731
        R, M = env.R * RSUN, p.M * MSUN
        self.tdyn = np.sqrt(R ** 3 / (G * M))
        r = sp("r") * RSUN
        rho, P, T = sp("rho"), np.exp(lnPn), sp("T")
        geff = sp("geff")
        phi = sp("phi")
        g = geff * (1 + phi)
        drdlnP = CubicSpline(lnP, pr["r"] * RSUN)(lnPn, 1)
        dlnPdr = 1 / drdlnP
        nab, nad = sp("nabla"), sp("nabla_ad")
        lnrho_s = CubicSpline(lnP, np.log(pr["rho"]))
        dlnrho_dr = lnrho_s(lnPn, 1) * dlnPdr
        dlnT_dr = nab * dlnPdr
        G1, G3m1, chiT = sp("Gamma1"), sp("G3m1"), sp("chiT")
        Cp, Cv = sp("Cp"), sp("Cv")
        gam = Cp / Cv
        kT, kr = sp("kT"), sp("krho")
        kap = sp("kappa")
        K = 4 * mp.A_RAD * C_LIGHT * T ** 3 / (3 * kap * rho)
        Lr = p.L * LSUN
        Lrad = Lr * nab / sp("nabla_rad")
        Lc_spl = CubicSpline(lnP, p.L * LSUN * (1 - pr["nabla"] / pr["nabla_rad"]))
        Lc = Lc_spl(lnPn)
        dLc_dr = Lc_spl(lnPn, 1) * dlnPdr
        Frad0 = Lrad / (4 * np.pi * r ** 2)
        divFc = dLc_dr / (4 * np.pi * r ** 2)
        divFc_s = CubicSpline(lnP, (Lc_spl(lnP, 1) / CubicSpline(lnP, pr["r"] * RSUN)(lnP, 1)) / (4 * np.pi * (pr["r"] * RSUN) ** 2))
        ddivFc_dr = divFc_s(lnPn, 1) * dlnPdr
        Dr = np.diag(dlnPdr * dxdlnP) @ D        # d/dr acting on nodal values
        self.Dr = Dr
        wr = np.zeros(N + 1)                      # trapezoid weights in r on the nodes
        wr[1:] += 0.5 * np.abs(np.diff(r))
        wr[:-1] += 0.5 * np.abs(np.diff(r))
        self.wr = wr
        self.store = dict(r=r, rho=rho, P=P, T=T, g=g, nab=nab, nad=nad, K=K, Frad0=Frad0, Lc=Lc,
                          divFc=divFc, logT=np.log10(T), Lr=Lr)
        n = N + 1
        I = np.eye(n)
        Z = np.zeros((n, n))
        L2 = l * (l + 1)
        td, td2 = self.tdyn, self.tdyn ** 2
        dg = np.diag
        # variable blocks: 0 xi(=xi_r/R), 1 ur(=u_r td/R), 2 uh, 3 d(=rho'/rho), 4 e(=s'/cp)
        # helpers: pi = p'/P = G1 d + chiT gam e ; tau = T'/T = G3m1 d + gam e
        nb = 6 if conv == "tdc" else 5   # block 5 (tdc only): f = Lagrangian delta F_c / F_c (radial)
        self.nb = nb
        Pi = [Z, Z, Z, dg(G1), dg(chiT * gam)] + [Z] * (nb - 5)
        Tau = [Z, Z, Z, dg(G3m1), dg(gam)] + [Z] * (nb - 5)
        A = [[Z] * nb for _ in range(nb)]
        B = [[Z] * nb for _ in range(nb)]
        # (1) lambda xi = ur
        B[0][0] = I
        A[0][1] = I
        # (2) continuity
        B[1][3] = I
        A[1][1] = -R * (Dr + dg(2 / r + dlnrho_dr))
        A[1][2] = dg(R * L2 / r)
        # (3) radial momentum: lambda ur = (td^2/R) [ -(1/rho)(P dpi/dr + pi dP/dr) - g d ]
        B[2][1] = I
        PiM = list(Pi)   # pressure perturbation seen by the momentum equations (gas + turbulent)
        if conv == "tdc" and tdc_pt:
            # turbulent pressure P_t = phi P (phi from the equilibrium model, f_turb > 0).
            # Lagrangian dP_t/P_t = drho/rho + 2 dv/v, dv/v = (f - drho/rho - dT/T)/3 (F_c ~ rho T v^3).
            # Eulerian P_t'/P = phi * dP_t/P_t - xi_r dP_t/dr / P, with dP_t/dr = phi dP/dr (as in envelope.py)
            phi_n = sp("phi")
            lagR_ = [Z] * nb; lagR_[3] = I; lagR_[0] = dg(R * dlnrho_dr)
            lagT_ = [Tau[k] for k in range(nb)]; lagT_[0] = lagT_[0] + dg(R * dlnT_dr)
            for k in range(nb):
                PtL = (1 / 3) * lagR_[k] - (2 / 3) * lagT_[k] + ((2 / 3) * I if k == 5 else Z)
                PiM[k] = PiM[k] + dg(phi_n) @ PtL
            PiM[0] = PiM[0] - dg(R * phi_n * dlnPdr)
            self.store.update(phi=phi_n)
        for k in range(nb):
            A[2][k] = (td2 / R) * (-(dg(P / rho) @ Dr @ PiM[k]) - dg(P * dlnPdr / rho) @ PiM[k])
        A[2][3] = A[2][3] - dg(td2 / R * g)
        if l == 0:
            A[2][0] = A[2][0] + dg(4 * np.pi * G * rho * td2)
        # (4) horizontal momentum
        B[3][2] = I
        for k in range(nb):
            A[3][k] = -(td2 / R) * dg(P / (rho * r)) @ PiM[k]
        # (5) energy: lambda e = td [ -u_r (nab-nad) dlnP/dr - divF'/(rho T cp) + xi_r * conv term ]
        B[4][4] = I
        A[4][1] = dg(-R * (nab - nad) * dlnPdr)
        # F'_r = -K T dtau/dr + Frad0 [ (4-kT) tau - (1+kr) d ]
        Fr = [-(dg(K * T) @ Dr @ Tau[k]) + dg(Frad0 * (4 - kT)) @ Tau[k] for k in range(nb)]
        Fr[3] = Fr[3] - dg(Frad0 * (1 + kr))
        if conv == "dLc":
            # delta L_c = 0  ->  F_c,r' = -xi_r dF_c0/dr  (radial Eulerian conv. flux), horizontal part ignored
            Fc0 = Lc / (4 * np.pi * r ** 2)
            dFc0 = CubicSpline(lnPn, Fc0)(lnPn, 1) * dlnPdr
            Fr[0] = Fr[0] + dg(-dFc0 * R)  # Lagrangian delta F_c,r = 0 -> F_c' = -xi dF_c0/dr
        if conv == "tdc":
            # simplified local time-dependent convection (Unno-type relaxation):
            # (1 + lambda tau_c) f = f_QS,  f_QS from MLT F_c ~ rho^1/2 T P^1/2 (nab-nad)^3/2
            Fc0 = Lc / (4 * np.pi * r ** 2)
            dFc0 = CubicSpline(lnPn, Fc0)(lnPn, 1) * dlnPdr
            Fr[0] = Fr[0] + dg(-dFc0 * R)
            Fr[5] = Fr[5] + dg(Fc0)
            lagT = [Tau[k] for k in range(nb)]; lagT[0] = lagT[0] + dg(R * dlnT_dr)
            lagP = [Pi[k] for k in range(nb)]; lagP[0] = lagP[0] + dg(R * dlnPdr)
            lagR = [Z] * nb; lagR[3] = I; lagR[0] = dg(R * dlnrho_dr)
            sad = nab - nad
            X = np.where((Lc / Lr > 1e-3) & (sad > 0), np.minimum(1.5 / np.maximum(sad, 1e-30), tdc_Xmax), 0.0)
            Hp_n, vc_n = sp("Hp"), np.maximum(sp("vc"), 1.0)
            alp = env.p.alpha if tdc_alpha is None else tdc_alpha
            tauc = tdc_tscale * alp * Hp_n / vc_n
            self.store.update(tauc=tauc, X=X)
            B[5][5] = dg(tauc / td)
            A[5][5] = -I
            self.store.update(nu_t=alp * Hp_n * vc_n * (Lc / Lr > 1e-3) / 3)
            if tdc_dnad:
                # partial derivatives of ln nabla_ad w.r.t. lnP (fixed T) and lnT (fixed P) from the EOS
                from .envelope import Micro
                mic = Micro(env.p.Z, getattr(env.p, "kap_lowT", 1.0))
                lnT_n, h = np.log(T), 1e-3
                na = lambda a, b: np.log(mic.state(a, b)["nabla_ad"])  # noqa: E731
                aP = (na(lnPn + h, lnT_n) - na(lnPn - h, lnT_n)) / (2 * h)
                aT = (na(lnPn, lnT_n + h) - na(lnPn, lnT_n - h)) / (2 * h)
            if tdc_nonlocal > 0:
                # Gough-type non-local averaging of the convective-flux response over the eddy:
                # dF_c,i = sum_j K_ij F_c0,j f_QS,j / sum_j K_ij F_c0,j,  K = exp(-|r_i-r_j| / (a alpha H_p,i))
                Lam = tdc_nonlocal * alp * Hp_n
                wF = self.wr * np.where(Lc / Lr > 1e-3, Fc0, 0.0)
                Kmat = np.exp(-np.abs(r[:, None] - r[None, :]) / Lam[:, None]) * wF[None, :]
                Smat = Kmat / np.maximum(Kmat.sum(axis=1, keepdims=True), 1e-300)
            else:
                Smat = I
            for k in range(5):
                dnab = dg(1 / dlnPdr) @ (Dr @ lagT[k] - dg(nab) @ Dr @ lagP[k])
                if tdc_dnad:
                    dnab = dnab - dg(nad) @ (dg(aP) @ lagP[k] + dg(aT) @ lagT[k])
                A[5][k] = Smat @ (0.5 * lagR[k] + lagT[k] + 0.5 * lagP[k] + dg(X) @ dnab)
        divF = [Dr @ Fr[k] + dg(2 / r) @ Fr[k] + L2 * dg(K * T / r ** 2) @ Tau[k] for k in range(nb)]
        coef = dg(kscale * td / (rho * T * Cp))
        for k in range(nb):
            A[4][k] = A[4][k] - coef @ divF[k]
        if conv == "saio":
            A[4][0] = A[4][0] + dg(kscale * td / (rho * T * Cp) * ddivFc_dr * R)
        A = np.block(A)
        B = np.block(B)
        # ---- boundary conditions (replace rows) ----
        top_i, bot_i = 0, N

        def row(eq, i):
            return eq * n + i

        # outer mechanical: delta p = 0 -> pi + xi R dlnP/dr = 0
        rr = row(2, top_i)
        A[rr] = 0
        B[rr] = 0
        for k in (3, 4):
            A[rr, k * n + top_i] = np.diag(Pi[k])[top_i]
        A[rr, 0 * n + top_i] = R * dlnPdr[top_i]
        # outer thermal: dF/F = 4 dT/T (Lagrangian), F = Frad0 at top
        rr = row(4, top_i)
        A[rr] = 0
        B[rr] = 0
        for k in range(nb):
            A[rr, k * n:(k + 1) * n] += Fr[k][top_i] / Frad0[top_i]
            A[rr, k * n + top_i] -= 4 * np.diag(Tau[k])[top_i]
        A[rr, 0 * n + top_i] += -2 * R / r[top_i] - 4 * R * dlnT_dr[top_i]
        # inner: u_r = 0, e = 0
        rr = row(2, bot_i)
        A[rr] = 0
        B[rr] = 0
        A[rr, 1 * n + bot_i] = 1
        rr = row(4, bot_i)
        A[rr] = 0
        B[rr] = 0
        A[rr, 4 * n + bot_i] = 1
        self.A, self.B = A, B
        self.Pi, self.Tau = Pi, Tau
        self.store.update(Hp=sp("Hp"), vc=sp("vc"))

    def visc_rate(self, vec, nu=None):
        """First-order damping rate [1/t_dyn] from turbulent viscosity nu [cm^2/s] for eigenvector vec:
        -t_dyn * int rho nu (|du_r/dr|^2 + l(l+1)|r d(u_h/r)/dr|^2) dV / int rho (|u_r|^2 + l(l+1)|u_h|^2) dV."""
        n, st = self.N + 1, self.store
        nu = st["nu_t"] if nu is None else nu
        ur, uh = vec[n:2 * n], vec[2 * n:3 * n]
        r, rho, L2 = st["r"], st["rho"], self.l * (self.l + 1)
        w = self.wr * rho * r ** 2
        num = np.sum(w * nu * (np.abs(self.Dr @ ur) ** 2 + L2 * np.abs(r * (self.Dr @ (uh / r))) ** 2))
        den = np.sum(w * (np.abs(ur) ** 2 + L2 * np.abs(uh) ** 2))
        return -self.tdyn * num / den

    def solve(self):
        w, v = eig(self.A, self.B)
        ok = np.isfinite(w)
        return w[ok], v[:, ok]

    def modes(self, kind="ocm", max_period_factor=200.0):
        """Return a list of Mode sorted by growth rate.

        kind='ocm'   growing oscillatory modes with omega_r below the radial-fundamental
                     range (oscillatory convective modes)
        kind='all'   every finite eigenvalue
        """
        w, v = self.solve()
        n = self.N + 1
        out = []
        st = self.store
        for lam, vec in zip(w, v.T):
            om, gr = abs(lam.imag), lam.real
            if kind == "ocm" and not (gr > 1e-4 and om > 1e-3 and om < 1.5):
                continue
            if om <= 1e-6:
                continue
            xi = vec[0:n]
            d, e = vec[3 * n:4 * n], vec[4 * n:5 * n]
            k = np.argmax(np.abs(xi))
            ph = xi[k] / abs(xi[k])
            xi, d, e = xi / ph, d / ph, e / ph
            nrm = np.abs(xi).max()
            xi = xi / nrm
            tau = (np.diag(self.Tau[3]) * d + np.diag(self.Tau[4]) * e) / nrm
            # count sign changes of Re(xi) where |xi| is non-negligible
            re = xi.real
            sig = np.abs(xi) > 0.05
            s = np.sign(re[sig])
            nodes = int(np.sum(s[1:] != s[:-1]))
            out.append(Mode(lam=lam, omega_r=om, eta=gr, period_days=2 * np.pi * self.tdyn / om / 86400,
                            nodes=nodes, peak_logT=float(st["logT"][k]), xi=xi, logT=st["logT"], dT_T=tau))
        out.sort(key=lambda m: -m.eta)
        return out


def radial_periods(env: Envelope, N=160, logT_in=6.3, nmodes=3):
    """Periods [d] of the lowest radial (l=0) modes, for checking the model scale."""
    op = Operator(env, l=0, N=N, logT_in=logT_in)
    w, _ = op.solve()
    om = np.abs(w.imag)
    sel = (om > 0.3) & (np.abs(w.real) < 0.5 * om)
    om = np.sort(np.unique(np.round(om[sel], 6)))
    return 2 * np.pi * op.tdyn / om[:nmodes] / 86400, om[:nmodes]


def find_ocm(env: Envelope, l=1, Ns=(200, 240), logT_in=4.5, tau_top=0.01, stretch=6.0,
             conv="saio", tol=0.04, max_abs=4.0, min_eta=0.0, **kw):
    """Oscillatory convective modes converged between two resolutions.

    Returns a list of dicts (lam, omega_r, eta, period_days, frac_outer) sorted by
    growth rate; frac_outer is the share of |xi_r/r|^2 above logT=4.0.
    """
    pr = env.prof
    lnPt = float(np.interp(np.log(tau_top), np.log(pr["tau"]), pr["lnP"]))
    sols = []
    for N in Ns:
        op = Operator(env, l=l, N=N, logT_in=logT_in, lnP_top=lnPt, stretch=stretch, conv=conv, **kw)
        w, v = op.solve()
        sel = (np.abs(w) < max_abs) & (w.imag > 0.02) & (w.real > min_eta)
        sols.append((w[sel], v[:, sel], op))
    (w1, _, _), (w2, v2, op2) = sols[0], sols[1]
    out = []
    n = op2.N + 1
    for j, lam in enumerate(w2):
        if len(w1) == 0:
            break
        d = np.min(np.abs(w1 - lam))
        if d > tol * abs(lam):
            continue
        xi = v2[:n, j] / op2.store["r"]
        wgt = np.abs(xi) ** 2
        outer = op2.store["logT"] < 4.0
        extra = {}
        if "nu_t" in op2.store:
            extra["visc"] = float(op2.visc_rate(v2[:, j]))
            tc = op2.store["tauc"] / op2.tdyn
            ww = wgt * (op2.store["X"] > 0)
            extra["om_tauc"] = float(np.sum(ww * tc) / max(ww.sum(), 1e-300) * lam.imag)
        out.append(dict(**extra, lam=complex(lam), omega_r=float(lam.imag), eta=float(lam.real),
                        period_days=float(2 * np.pi * op2.tdyn / lam.imag / 86400),
                        frac_outer=float(wgt[outer].sum() / wgt.sum()), conv_err=float(d / abs(lam))))
    out.sort(key=lambda d: -d["eta"])
    return out
