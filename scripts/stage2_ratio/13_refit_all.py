"""Stage 2 / ratio: re-derive both periods for ALL OGLE-III ratios with N = 7-13 using a
different method from the catalogue (simultaneous fit, not sequential prewhitening).

Model per star: quadratic trend + LSP Fourier series (k = 1, 2) at f_L + sinusoid at f_p
(+ a sinusoid at the star's remaining catalogue period, as a nuisance term). f_L and f_p are
fitted jointly (variable projection, Nelder-Mead from the catalogue values, kept within +-2 %).
If the integer excess survives in the refitted ratios of the whole sample, it is in the
light curves, not in the catalogue's period-search procedure.
Output: results/stage2_ratio/refit_all.csv, refit_excess.csv
"""
from pathlib import Path
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml import ogle3  # noqa: E402
OUT = ROOT / "results" / "stage2_ratio"
DATA = ROOT / "data" / "ogle3"


def basis(t, fL, fp, fx, t0):
    X = [np.ones_like(t), (t - t0) / 1000, ((t - t0) / 1000) ** 2]
    for k in (1, 2):
        X += [np.cos(2 * np.pi * k * fL * t), np.sin(2 * np.pi * k * fL * t)]
    X += [np.cos(2 * np.pi * fp * t), np.sin(2 * np.pi * fp * t)]
    if fx is not None:
        X += [np.cos(2 * np.pi * fx * t), np.sin(2 * np.pi * fx * t)]
    return np.array(X).T


def fit(args):
    g, row, fx = args
    f = DATA / g / "photI" / f"{row['id']}.dat"
    if not f.exists() or f.stat().st_size == 0:
        return None
    d = np.loadtxt(f, ndmin=2)
    t, m = d[:, 0], d[:, 1]
    t0 = t.mean()
    fL0, fp0 = 1 / row["PL"], 1 / row["Pp"]

    def chi(p):
        fL, fp = fL0 * (1 + p[0]), fp0 * (1 + p[1])
        if abs(p[0]) > 0.02 or abs(p[1]) > 0.02:
            return 1e9
        X = basis(t, fL, fp, fx, t0)
        c, *_ = np.linalg.lstsq(X, m, rcond=None)
        return ((m - X @ c) ** 2).sum()

    # coarse grid on f_p (multi-modal), then local polish
    grid = [(0.0, q) for q in np.linspace(-0.015, 0.015, 31)]
    p0 = min(grid, key=chi)
    res = minimize(chi, p0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-10, maxiter=400))
    fL, fp = fL0 * (1 + res.x[0]), fp0 * (1 + res.x[1])
    return dict(galaxy=g, id=row["id"], N_cat=row["N"], r_cat=row["r"], r_fit=fp / fL,
                dPL=res.x[0], dPp=res.x[1], n=len(t))


def main():
    jobs = []
    for g in ("lmc", "smc"):
        T = pd.read_csv(OUT / f"ogle3_{g}_ratios.csv")
        allp = T.groupby("id").Pp.apply(list)
        ogle3.fetch_lightcurves(DATA, g, sorted(set(T[T.N.between(7, 13)].id)))
        for _, row in T[T.N.between(7, 13)].iterrows():
            others = [p for p in allp[row["id"]] if p != row["Pp"]]
            fx = 1 / others[0] if others else None
            jobs.append((g, row.to_dict(), fx))
    with Pool(4) as p:
        res = [r for r in p.map(fit, jobs, chunksize=20) if r]
    R = pd.DataFrame(res)
    R["N_fit"] = np.round(R.r_fit).astype(int)
    R["phi_fit"] = R.r_fit - R.N_fit
    R.to_csv(OUT / "refit_all.csv", index=False)
    rows = []
    for g in ("lmc", "smc"):
        for lab, lo, hi in [("N7-9", 7, 9), ("N10-13", 10, 13)]:
            for which in ("cat", "fit"):
                G = R[(R.galaxy == g) & R[f"N_{which}"].between(lo, hi)]
                phi = (G.r_cat - G.N_cat) if which == "cat" else G.phi_fit
                a = phi.abs()
                obs = int((a < 0.03).sum()); exp = ((a >= .2) & (a < .5)).sum() / .3 * .03
                gap = ((a >= .06) & (a < .2)).sum() / .14 / (((a >= .2) & (a < .5)).sum() / .3)
                rows.append(dict(galaxy=g, Nrange=lab, periods=which, n=len(G), obs=obs, exp=round(exp, 1),
                                 ratio=round(obs / exp, 2), z=round((obs - exp) / np.sqrt(exp), 1),
                                 gap_density=round(gap, 2)))
    S = pd.DataFrame(rows)
    S.to_csv(OUT / "refit_excess.csv", index=False)
    print(S.to_string())
    print("median |r_fit - r_cat|:", R.groupby("galaxy").apply(lambda G: np.median(abs(G.r_fit - G.r_cat))).to_dict())


if __name__ == "__main__":
    main()
