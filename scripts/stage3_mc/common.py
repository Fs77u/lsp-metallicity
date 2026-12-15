"""Shared settings for stage 3 (OGLE-III Magellanic Cloud LSP x metallicity)."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml import ogle3  # noqa: E402

DATA = Path("/home/user/ogle")            # OGLE-III LPV catalogue + phot/I + maps (not committed)
OUT = ROOT / "results" / "stage3_mc"
OUT.mkdir(parents=True, exist_ok=True)
# distance moduli: Pietrzynski+2019 (LMC), Graczyk+2020 (SMC); mean A_I (Skowron+2021 maps, typical)
DM = {"lmc": 18.477, "smc": 18.977}
AI = {"lmc": 0.10, "smc": 0.05}
MI_TRGB = -4.05
# M_I bins. Gaia M_RP band -3.8..-2 maps to roughly M_I -3.9..-2.1
BINS = [-6.0, -4.6, -4.05, -3.7, -3.4, -3.1, -2.8, -2.5, -2.1]
# mean [Fe/H] of the red-giant populations (Ca-triplet spectroscopy;
# used only to turn a rate ratio into a slope per dex
FEH = {"lmc": -0.42, "smc": -0.97}   # Cole+2005 CaT; Dobbie+2014 CaT


def catalogue(g):
    df = ogle3.load(DATA, g)
    if g == "lmc":
        idt = pd.read_fwf(DATA / g / "ident.dat", colspecs=[(0, 18), (20, 28), (29, 35), (43, 46), (47, 48)],
                          header=None, names=["id", "field", "dbno", "evo", "sp"])
    else:
        idt = pd.read_fwf(DATA / g / "ident.dat", colspecs=[(0, 18), (20, 28), (29, 35), (43, 44)],
                          header=None, names=["id", "field", "dbno", "sp"])
    df = df.merge(idt, on="id")
    df["sp"] = df.sp.astype(str)
    rem = pd.read_fwf(DATA / g / "remarks.txt", colspecs=[(0, 18), (19, 80)], header=None, names=["id", "rem"])
    df["ell_flag"] = df.id.isin(set(rem.id[rem.rem.str.contains("ECL|ELL", na=False)]))
    df["MI"] = df.I - DM[g] - AI[g]
    df["galaxy"] = g
    return df


def lightcurve(g, sid):
    d = np.loadtxt(DATA / g / "phot" / "I" / f"{sid}.dat", ndmin=2)
    return d[:, 0], d[:, 1], d[:, 2]


def d_ridge(df, n_iter=6, clip=2.5):
    """log10 P_D = c0*M_I + c1 from catalogue LSP stars (any of P1..P3 in 200-3000 d), sigma-clipped."""
    L = df[df.lsp_flag]
    P = L[["P1", "P2", "P3"]].to_numpy(float)
    MI = L.MI.to_numpy(float)
    lp = np.log10(P)
    m = (lp > 2.25) & (lp < 3.4)
    x = np.repeat(MI[:, None], 3, 1)[m]
    y = lp[m]
    for _ in range(n_iter):
        c = np.polyfit(x, y, 1)
        r = y - np.polyval(c, x)
        s = 1.4826 * np.median(np.abs(r))
        k = np.abs(r) < clip * s
        x, y = x[k], y[k]
    return c, s


def dband(c, s, MI, nsig=3.0):
    mid = np.polyval(c, MI)
    return 10 ** (mid - nsig * s), 10 ** (mid + nsig * s)
