"""Post-hoc vetting (documented deviation, applied identically to injections):
V1 clean: drop G transits with flux_over_error < 0.3*median, iterative 5-sigma clip about the best model.
V2 rise time: M6 = fast-rise/exp-decay with resolved rise time tr (grid 20-1000 d). Impact => unresolved rise.
   Fail if BIC(M6) < BIC(M5) - 10 (a slow rise is clearly preferred).
V3 robust colour: BP/RP amplitude ratios with 4-sigma MAD clipping."""
import numpy as np, pandas as pd
from numpy.linalg import lstsq

def _lin(X, y, w):
    A = X*w[:, None]; b = y*w
    p, *_ = lstsq(A, b, rcond=None); r = b - A@p
    return r@r, p

def shape(t, t0, tau, tr=0.0):
    x = np.where(t >= t0, np.exp(-(t-t0)/tau), 0.0)
    if tr > 0: x = np.where(t < t0, np.exp(np.minimum(t-t0, 0)/tr), x)
    return x

def fit_bumps(t, y, e):
    w = 1/e; N = len(t); best5 = (np.inf, None); best6 = (np.inf, None)
    for tau in np.geomspace(15/np.log(2), 3000/np.log(2), 24):
        for t0 in np.r_[np.linspace(t[0]-3*tau, t[0]-1, 6), t[:-3]+0.01]:
            x = shape(t, t0, tau)
            if (x > 1e-3).sum() < 3: continue
            c, p = _lin(np.c_[np.ones(N), x], y, w)
            if p[1] > 0 and c < best5[0]: best5 = (c, (t0, tau, 0.0, p[1]))
            for tr in (20, 40, 80, 160, 320, 640):
                x6 = shape(t, t0, tau, tr)
                c6, p6 = _lin(np.c_[np.ones(N), x6], y, w)
                if p6[1] > 0 and c6 < best6[0]: best6 = (c6, (t0, tau, tr, p6[1]))
    return best5[0] + 4*np.log(N), best5[1], best6[0] + 5*np.log(N), best6[1]

def vet_lc(t, F, Fe, foe, sigfov, bands=None):
    """t,F,Fe: G epoch arrays; foe: flux_over_error; bands: dict b->(tb,Fb,Feb). Returns dict."""
    ok = np.isfinite(F) & (F > 0) & (foe > 0.3*np.nanmedian(foe))
    t, F, Fe = t[ok], F[ok], Fe[ok]
    med = np.median(F); y = F/med - 1; e = np.maximum(Fe/med, sigfov)
    # isolated outliers: >5 sigma from the median of other transits within +-3 d
    keep = np.ones(len(t), bool)
    for i in range(len(t)):
        nb = (np.abs(t - t[i]) < 3) & (np.arange(len(t)) != i)
        if nb.sum() >= 1 and abs(y[i] - np.median(y[nb])) > 5*np.hypot(e[i], np.median(e[nb])): keep[i] = False
    b5, p5, b6, p6 = fit_bumps(t[keep], y[keep], e[keep])
    if p5 is None: return dict(v_ok=False)
    t0, tau, _, A = p5
    out = dict(v_ok=True, v_ncl=int((~keep).sum()), v_t0=t0, v_thalf=tau*np.log(2), v_A=A,
               v_dbic56=b5 - b6, v_tr=p6[2] if p6 else np.nan, v_rise_fail=bool(b6 < b5 - 10))
    # alternatives on the cleaned set, for S4 recheck
    tk, yk, ek = t[keep], y[keep], e[keep]; N = len(tk); w = 1/ek; tt = (tk - tk.mean())/1000
    alts = [_lin(np.ones((N, 1)), yk, w)[0] + np.log(N), _lin(np.c_[np.ones(N), tt], yk, w)[0] + 2*np.log(N),
            _lin(np.c_[np.ones(N), tt, tt**2], yk, w)[0] + 3*np.log(N)]
    for P in np.geomspace(100, 4000, 60):
        ph = 2*np.pi*tk/P; alts.append(_lin(np.c_[np.ones(N), np.sin(ph), np.cos(ph)], yk, w)[0] + 4*np.log(N))
    out["v_dbic"] = min(alts) - b5
    xk = shape(tk, t0, tau); out["v_peaksig"] = A*xk.max()/np.median(ek)
    if bands:
        for bnd, (tb, Fb, Feb) in bands.items():
            g = np.isfinite(Fb) & (Fb > 0); tb, Fb, Feb = tb[g], Fb[g], Feb[g]
            if len(tb) < 15: out[f"v_a{bnd}"] = out[f"v_e{bnd}"] = np.nan; continue
            yb = Fb/np.median(Fb) - 1; xb = shape(tb, t0, tau); kb = np.ones(len(tb), bool)
            for _ in range(5):
                q = kb & (xb < 0.05)
                s = 1.4826*np.median(np.abs(yb[q] - np.median(yb[q]))) if q.sum() > 8 else np.std(yb[kb])
                eb = np.maximum(Feb/np.median(Fb), s)
                X = np.c_[np.ones(len(tb)), xb]
                _, p = _lin(X[kb], yb[kb], 1/eb[kb]); r = (yb - X@p)/eb
                new = np.abs(r) < 4
                if (new == kb).all(): break
                kb = new
            Xw = X[kb]/eb[kb, None]; cov = np.linalg.inv(Xw.T@Xw)
            out[f"v_a{bnd}"] = p[1]/A; out[f"v_e{bnd}"] = np.sqrt(cov[1, 1])/A
    return out
