"""OGLE-III LPV catalogue (Soszynski+2009 LMC, 2011 SMC): download, load, LSP / pulsation periods."""
from __future__ import annotations

from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

BASE = "https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/{g}/lpv/"
FILES = ["Miras.dat", "SRVs.dat", "OSARGs.dat", "remarks.txt", "ident.dat"]


def download(root: Path, galaxies=("lmc", "smc")):
    for g in galaxies:
        d = Path(root) / g
        d.mkdir(parents=True, exist_ok=True)
        for f in FILES:
            if not (d / f).exists():
                subprocess.run(["curl", "-sf", "-o", str(d / f), BASE.format(g=g) + f], check=True)


def fetch_lightcurves(root: Path, g: str, ids, band="I", nproc=8):
    d = Path(root) / g / f"phot{band}"
    d.mkdir(parents=True, exist_ok=True)
    todo = [i for i in ids if not (d / f"{i}.dat").exists()]
    if todo:
        url = BASE.format(g=g) + f"phot/{band}/"
        cmd = f"xargs -P {nproc} -I{{}} curl -sf -o {d}/{{}}.dat {url}{{}}.dat"
        subprocess.run(cmd, shell=True, input="\n".join(todo), text=True, check=False)
    return d


def load(root: Path, g: str) -> pd.DataFrame:
    base = Path(root) / g
    cols = ["id", "I", "V", "P1", "A1", "P2", "A2", "P3", "A3"]
    dfs = []
    for f, t in [("Miras.dat", "Mira"), ("SRVs.dat", "SRV"), ("OSARGs.dat", "OSARG")]:
        x = pd.read_csv(base / f, sep=r"\s+", header=None, names=cols,
                        na_values=["-", "-99.99", "-99.999", "99.999", "99.99"])
        x["type"] = t
        dfs.append(x)
    df = pd.concat(dfs, ignore_index=True)
    rem = pd.read_fwf(base / "remarks.txt", colspecs=[(0, 18), (19, 80)], header=None, names=["id", "rem"])
    df["lsp_flag"] = df.id.isin(set(rem.id[rem.rem.str.contains("LSP", na=False)]))
    df["W"] = df.I - 1.55 * (df.V - df.I)          # Wesenheit index W_I
    return df


def sequence_d_ridge(L: pd.DataFrame, n_iter=5, clip=2.5):
    """Fit log P = c0*W + c1 to the sequence-D periods of LSP-flagged stars (sigma-clipped)."""
    P = L[["P1", "P2", "P3"]].to_numpy(float)
    W = L.W.to_numpy(float)
    lp = np.log10(P)
    m = (lp > 2.3) & (lp < 3.2) & np.isfinite(W)[:, None]
    x = np.repeat(W[:, None], 3, 1)[m]
    y = lp[m]
    for _ in range(n_iter):
        c = np.polyfit(x, y, 1)
        res = y - np.polyval(c, x)
        s = 1.4826 * np.median(np.abs(res))
        k = np.abs(res) < clip * s
        x, y = x[k], y[k]
    return c, s


def ratios(df: pd.DataFrame, nsig=3.0) -> pd.DataFrame:
    """One row per (LSP star, pulsation period): r = P_LSP / P_puls.

    LSP period = the largest-amplitude catalogue period inside the sequence-D band
    (|log P - ridge| < nsig*sigma). Pulsation periods = the other catalogue periods
    lying below the band (shorter). Periods above the band (trends) are ignored.
    """
    L = df[df.lsp_flag].reset_index(drop=True)
    c, s = sequence_d_ridge(L)
    P = L[["P1", "P2", "P3"]].to_numpy(float)
    A = L[["A1", "A2", "A3"]].to_numpy(float)
    off = np.log10(P) - np.polyval(c, L.W.to_numpy(float))[:, None]
    onD = np.abs(off) < nsig * s
    iL = np.argmax(np.where(onD, A, -1), 1)
    has = onD.any(1)
    rows = []
    for i in np.where(has)[0]:
        for j in range(3):
            if j == iL[i] or not (off[i, j] < -nsig * s) or not np.isfinite(P[i, j]):
                continue
            r = P[i, iL[i]] / P[i, j]
            rows.append((L.id[i], L.type[i], L.W[i], L.I[i], L.V[i], P[i, iL[i]], A[i, iL[i]],
                         P[i, j], A[i, j], j + 1, r))
    out = pd.DataFrame(rows, columns=["id", "type", "W", "I", "V", "PL", "AL", "Pp", "Ap", "p_index", "r"])
    out["N"] = np.round(out.r).astype(int)
    out["phi"] = out.r - out.N
    out.attrs["ridge"] = (c.tolist(), float(s))
    return out


def design(t, f, K, t0):
    """Quadratic trend + K-harmonic Fourier series at frequency f."""
    X = [np.ones_like(t), (t - t0) / 1000, ((t - t0) / 1000) ** 2]
    for k in range(1, K + 1):
        X += [np.cos(2 * np.pi * k * f * t), np.sin(2 * np.pi * k * f * t)]
    return np.array(X).T


def refine_lsp(t, m, PL, span=0.03, n=121):
    t0 = t.mean()
    fs = np.linspace((1 - span) / PL, (1 + span) / PL, n)
    best = min(fs, key=lambda f: ((m - design(t, f, 1, t0) @ np.linalg.lstsq(design(t, f, 1, t0), m, rcond=None)[0]) ** 2).sum())
    return best
