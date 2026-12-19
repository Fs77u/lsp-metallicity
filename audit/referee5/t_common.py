"""Shared helpers for audit/referee5 (pre-registered in PREREGISTRATION.md, commit 358951d)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402

EDGES = np.arange(-9.0, -4.5 + 1e-9, 0.25)  # same fixed grid as followup5 (headline fits)


def beta(dd, covs=("FE",), y="y", name="FE"):
    dd = dd.dropna(subset=["MKs", y, *covs])
    if len(dd) < 30 or dd[y].nunique() < 2:
        return {"n": int(len(dd)), "beta": float("nan"), "se": float("nan")}
    lab = np.unique(np.digitize(dd.MKs, EDGES), return_inverse=True)[1]
    X, n, _ = design(dd, list(covs), bins=lab); r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef(name)
    return {"n": int(len(dd)), "n_lsp": int(dd[y].sum()), "beta": float(b), "se": float(se), "converged": bool(r.converged)}


def ivw(rs):
    rs = [r for r in rs if np.isfinite(r.get("beta", np.nan)) and np.isfinite(r.get("se", np.nan)) and r["se"] > 0]
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    m = float((w * b).sum() / w.sum())
    return {"beta": m, "se": float(1 / np.sqrt(w.sum())), "chi2": float((w * (b - m) ** 2).sum()), "k": len(rs),
            "n": int(sum(r["n"] for r in rs))}


def arrays(sids, L):
    m = {int(s): (f, a) for s, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude)}
    out = []
    for s in sids:
        out.append(split_fourier(*m[int(s)])[:2] if int(s) in m else (np.array([]), np.array([])))
    return out


def apuls(PA):
    """Largest G semi-amplitude among fundamentals outside the Eq. 10 LSP region (0 if none), and LSP amplitude."""
    P, Am = PA
    ok = np.isfinite(P) & np.isfinite(Am) & (P > 0); P, Am = P[ok], Am[ok]
    if len(P) == 0:
        return np.nan, np.nan
    lsp = (Am < 0.35) & (Am < 1e-7 * P ** 2.5)
    return (float(Am[~lsp].max()) if (~lsp).any() else 0.0), (float(Am[lsp].max()) if lsp.any() else np.nan)


APBINS = [("A_puls=0 (LSP-only)", -1, 0), ("0<A_puls<0.01", 0, 0.01), ("0.01-0.02", 0.01, 0.02),
          ("0.02-0.03", 0.02, 0.03), (">=0.03", 0.03, 9)]


def in_bin(ap, lo, hi):
    return (ap == 0) if lo < 0 else ((ap > lo) & (ap < hi) if lo == 0 else (ap >= lo) & (ap < hi))
