"""Frozen selection, matching and statistics for the Li-rich giant binarity test
(see lirich/docs/preregistration.md). Committed before any Gaia DR4 binarity data were read."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import chi2

TEFF = (3800, 5600)
FEH = (-1.0, 0.5)
BANDS = {"A": (2.8, 3.5), "B": (2.2, 2.8), "C": (1.0, 2.2)}
LI_RICH, LI_CTRL = 1.5, 1.2
K, CALIPER = 5, 3.0
SCALE = {"teff": 100.0, "logg": 0.1, "fe_h": 0.1, "phot_g_mean_mag": 0.5, "rv_nb_transits": 5.0}
NBOOT = 2000


def li_group(df, rich=LI_RICH):
    """'rich', 'ctrl' or None per star."""
    det = df.flag_a_li == 0
    ul = df.flag_a_li == 1
    rich_m = det & (df.a_li >= rich)
    ctrl_m = (det & (df.a_li < LI_CTRL)) | (ul & (df.a_li_upp_lim < LI_CTRL))
    g = pd.Series(None, index=df.index, dtype=object)
    g[ctrl_m] = "ctrl"
    g[rich_m] = "rich"
    return g


def base_sample(df):
    m = ((df.flag_sp == 0) & df.gaiadr3_source_id.notna()
         & df.teff.between(*TEFF) & (df.logg >= 1.0) & (df.logg < 3.5) & df.fe_h.between(*FEH)
         & (df.rv_nb_transits >= 5))
    return df[m].copy()


def band(df):
    b = pd.Series(None, index=df.index, dtype=object)
    for k, (lo, hi) in BANDS.items():
        b[(df.logg >= lo) & (df.logg < hi)] = k
    return b


def binflag(df, which="ab"):
    a = df.in_nss.astype(bool)
    b = (df.rv_renormalised_gof > 4) & (df.rv_nb_transits >= 10)
    return {"ab": a | b, "a": a, "b": b}[which].astype(float)


def match(rich, ctrl, extra=()):
    """For each Li-rich star, K nearest controls (with replacement). Returns (rich_kept, idx[n,K])."""
    cols = list(SCALE) + list(extra)
    sc = {**SCALE, "vsini": 2.0}
    X = np.column_stack([ctrl[c].to_numpy(float) / sc[c] for c in cols])
    Y = np.column_stack([rich[c].to_numpy(float) / sc[c] for c in cols])
    ok_c = np.isfinite(X).all(1)
    X, cidx = X[ok_c], np.flatnonzero(ok_c)
    ok_r = np.isfinite(Y).all(1)
    d, j = cKDTree(X).query(Y[ok_r], k=K)
    keep = d[:, -1] <= CALIPER
    rk = rich.iloc[np.flatnonzero(ok_r)[keep]]
    return rk, cidx[j[keep]], int((~keep).sum()) + int((~ok_r).sum())


def ratio(yr, yc_sets, sr=None, sc_sets=None, nboot=NBOOT, seed=1):
    """R = mean(yr)/mean(yc), optional sensitivity correction, bootstrap over Li-rich stars."""
    rng = np.random.default_rng(seed)
    n = len(yr)

    def est(ix):
        r = yr[ix].mean() / yc_sets[ix].mean()
        if sr is not None:
            r *= sc_sets[ix].mean() / sr[ix].mean()
        return r
    r0 = est(np.arange(n))
    bs = np.array([est(rng.integers(0, n, n)) for _ in range(nboot)])
    return dict(n=n, f_rich=float(yr.mean()), f_ctrl=float(yc_sets.mean()), R=float(r0),
                sigma=float(bs.std()), lo95=float(np.percentile(bs, 2.5)), hi95=float(np.percentile(bs, 97.5)))


def verdict(resA, resB):
    if resA["n"] < 100 or resA["sigma"] > 0.17:
        return "STOP: not enough power"
    if resA["R"] >= 1.5 and (resA["R"] - 1) / resA["sigma"] >= 3:
        return "PASS (H1)"
    if resA["hi95"] < 1.3 and resB["hi95"] < 1.3:
        return "FAIL (surviving-companion channel not dominant)"
    return "GREY"


# ---------- sensitivity (injection) ----------
G = 2.959122e-4  # AU^3 / (Msun day^2)
AU_KMS = 1731.456837  # AU/day -> km/s


def sensitivity(m1, sig, nep, nsim=200, seed=0, base_days=66 * 30.44):
    """Detection probability of a reference binary population per star (chi2 p<1e-6 vs constant)."""
    rng = np.random.default_rng(seed)
    out = np.empty(len(m1))
    for i, (M, s, N) in enumerate(zip(m1, sig, nep)):
        N = int(N)
        logP = rng.normal(5.03, 2.28, nsim * 3)
        logP = logP[(logP > 1) & (logP < 4)][:nsim]
        while len(logP) < nsim:
            x = rng.normal(5.03, 2.28, nsim)
            logP = np.concatenate([logP, x[(x > 1) & (x < 4)]])[:nsim]
        P = 10 ** logP
        q = rng.uniform(0.1, 1, nsim)
        e = rng.uniform(0, 0.6, nsim)
        cosi = rng.uniform(0, 1, nsim)
        om = rng.uniform(0, 2 * np.pi, nsim)
        a = (G * M * (1 + q) * P ** 2 / (4 * np.pi ** 2)) ** (1 / 3)
        Kv = 2 * np.pi * a * q / (1 + q) * np.sqrt(1 - cosi ** 2) / (P * np.sqrt(1 - e ** 2)) * AU_KMS
        t = rng.uniform(0, base_days, (nsim, N))
        Mmean = 2 * np.pi * (t / P[:, None] + rng.uniform(0, 1, nsim)[:, None])
        E = Mmean.copy()
        for _ in range(20):
            E = E - (E - e[:, None] * np.sin(E) - Mmean) / (1 - e[:, None] * np.cos(E))
        nu = 2 * np.arctan2(np.sqrt(1 + e[:, None]) * np.sin(E / 2), np.sqrt(1 - e[:, None]) * np.cos(E / 2))
        v = Kv[:, None] * (np.cos(nu + om[:, None]) + e[:, None] * np.cos(om[:, None]))
        v = v + rng.normal(0, s, (nsim, N))
        c2 = ((v - v.mean(1, keepdims=True)) ** 2).sum(1) / s ** 2
        out[i] = (chi2.sf(c2, N - 1) < 1e-6).mean()
    return out
