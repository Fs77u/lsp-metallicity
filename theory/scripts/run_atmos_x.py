"""x = omega * t_c of the thermostat layer from MARCS model atmospheres (task A2).

Track (Milky-Way field LPVs of the PR #11 sample, Miras removed):
  dK = M_Ks - M_K^TRGB ([M/H])  ->  log L = 3.46 - 0.4 dK
  P_LSP = 10^(2.62 - 0.11 dK) d       (median dominant LSP period per dK bin, PR #11 sample)
  log Teff = 3.57 - 0.10 (log L - 3.5) - 0.035 ([M/H] + 0.4)   (LMC relation of PR #10 + metal shift)
  log g from M (1.0 or 1.5 Msun), L, Teff.
MARCS models (spherical, m1.0, solar-scaled) are bilinearly interpolated in
(Teff, log g) at each [M/H] node on the lg tau_R grid; log g < 0 is extrapolated
linearly from 0.0/0.5 (only 1 % of MARCS log g = -0.5 models exist) and flagged.
Outputs theory/results/atmos_x_track.csv, atmos_x_profiles.csv, atmos_x.png
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from lsptheory import atmos as A  # noqa: E402

CACHE = Path.home() / "marcs"
OUT = ROOT / "results"
TEFFS = [3000, 3100, 3200, 3300, 3400, 3500, 3600, 3700, 3800, 3900, 4000, 4250, 4500]
LOGGS = [-0.5, 0.0, 0.5, 1.0, 1.5]
MHS = [-1.5, -1.0, -0.5, -0.25, 0.0, 0.25]
TAU_REF = [-4.0, -3.0, -2.0, -1.0]
LOGL_SUN = np.log10(3.828e33)


def load(teff, logg, mh):
    f = A.fetch(CACHE, teff, logg, mh)
    return None if f is None else A.read_mod(f)


def quantities(m, omega, l_over_H=2 * np.pi):
    """Depth profile of what matters, on the model's lg tau_R grid."""
    c = A.cooling(m, omega, l_over_H)
    # same with the total Rosseland mean as a LOWER bound on the true Planck-mean absorption
    t_R = c["cv"] / (16 * A.SIG * m["kR"] * m["T"] ** 3)
    # heat-capacity weight of each layer (column mass * c_v T)
    dm = np.gradient(m["rhox"])
    w = dm * c["cv"] * m["T"]
    return pd.DataFrame(dict(lgtau=m["lgtauR"], T=m["T"], rho=m["rho"], logx_Hm=np.log10(c["x_thin"]),
                             logx_R=np.log10(omega * t_R), logx_thick=np.log10(c["x"]), w=w))


def interp_model(teff, logg, mh, omega, l_over_H=2 * np.pi):
    """Bilinear interpolation of log x profiles in (Teff, log g) at one [M/H] node."""
    it = np.clip(np.searchsorted(TEFFS, teff) - 1, 0, len(TEFFS) - 2)
    t0, t1 = TEFFS[it], TEFFS[it + 1]
    gs = [g for g in LOGGS if g >= 0.0]
    extrap = logg < 0.0
    ig = np.clip(np.searchsorted(gs, logg) - 1, 0, len(gs) - 2)
    g0, g1 = gs[ig], gs[ig + 1]
    ft = (teff - t0) / (t1 - t0)
    fg = (logg - g0) / (g1 - g0)
    prof = {}
    for tt, wt in [(t0, 1 - ft), (t1, ft)]:
        for gg, wg in [(g0, 1 - fg), (g1, fg)]:
            m = load(tt, gg, mh)
            if m is None:
                return None
            q = quantities(m, omega, l_over_H)
            prof[(tt, gg)] = (q, wt * wg)
    base = next(iter(prof.values()))[0]
    out = base[["lgtau"]].copy()
    for col in ["T", "logx_Hm", "logx_R", "logx_thick"]:
        out[col] = sum(q[col].to_numpy() * w for q, w in prof.values())
    out["logw"] = sum(np.log10(q["w"].to_numpy()) * w for q, w in prof.values())
    out.attrs["extrap"] = extrap
    return out


def summarize(p):
    """Numbers per model: x at reference depths, tau where x_thick = 1, Newtonian damping weight."""
    r = {}
    for tr in TAU_REF:
        k = np.argmin(np.abs(p.lgtau - tr))
        r[f"logxHm_{tr:+.0f}"] = p.logx_Hm.iloc[k]
        r[f"logxR_{tr:+.0f}"] = p.logx_R.iloc[k]
    lx = p.logx_thick.to_numpy()
    j = np.where(lx > 0)[0]
    r["lgtau_x1"] = float(np.interp(0.0, lx[j[0] - 1:j[0] + 1], p.lgtau.to_numpy()[j[0] - 1:j[0] + 1])) if len(j) and j[0] > 0 else np.nan
    x = 10 ** lx
    w = 10 ** p.logw.to_numpy()
    r["D1_atm"] = float(np.sum(w * 2 * x / (1 + x**2)))         # Newtonian lag factor, H- + diffusion
    thin = p.lgtau.to_numpy() <= 0
    r["D1_thin"] = float(np.sum((w * 2 * x / (1 + x**2))[thin]))
    return r


def track(mh, mass=1.0, dteff=0.0, l_over_H=2 * np.pi, dK_grid=np.round(np.arange(-2.5, 2.51, 0.25), 2)):
    rows, profs = [], []
    for dK in dK_grid:
        logL = 3.46 - 0.4 * dK
        P = 10 ** (2.62 - 0.11 * dK) * 86400
        om = 2 * np.pi / P
        teff = 10 ** (3.57 - 0.10 * (logL - 3.5) - 0.035 * (mh + 0.4)) + dteff
        R = np.sqrt(10 ** (logL + LOGL_SUN) / (4 * np.pi * A.SIG * teff**4))
        logg = np.log10(6.674e-8 * mass * 1.989e33 / R**2)
        if not (TEFFS[0] <= teff <= TEFFS[-1]) or logg > 1.5 or logg < -0.75:
            continue
        p = interp_model(teff, logg, mh, om, l_over_H)
        if p is None:
            continue
        r = dict(mh=mh, mass=mass, dteff=dteff, l_over_H=l_over_H, dK=dK, logL=logL, P_d=P / 86400, teff=teff,
                 logg=logg, extrap=p.attrs["extrap"])
        r.update(summarize(p))
        rows.append(r)
        profs.append(p.assign(dK=dK, mh=mh, mass=mass))
    return pd.DataFrame(rows), pd.concat(profs) if profs else None


def main():
    allrows, allprof = [], []
    for mass in [1.0, 1.5]:
        for mh in MHS:
            for dteff in ([0.0, -150.0] if mass == 1.0 else [0.0]):
                for loh in ([2 * np.pi, 1.0] if (mass == 1.0 and dteff == 0) else [2 * np.pi]):
                    r, p = track(mh, mass, dteff, loh)
                    allrows.append(r)
                    if p is not None and dteff == 0 and loh == 2 * np.pi:
                        allprof.append(p)
    R = pd.concat(allrows, ignore_index=True)
    R.to_csv(OUT / "atmos_x_track.csv", index=False)
    pd.concat(allprof).to_csv(OUT / "atmos_x_profiles.csv", index=False)
    pd.set_option("display.width", 250)
    base = R[(R.mass == 1.0) & (R.dteff == 0) & (R.l_over_H > 6)]
    print(base[["mh", "dK", "logL", "P_d", "teff", "logg", "extrap", "logxHm_-2", "logxR_-2", "logxR_-4",
                "lgtau_x1", "D1_atm", "D1_thin"]].round(3).to_string(index=False))
    return R


if __name__ == "__main__":
    main()
