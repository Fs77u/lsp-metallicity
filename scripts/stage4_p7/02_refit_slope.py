"""P7 step 2: re-measure P_D and P_1O from the OGLE I light curves (simultaneous fit)
for the stratified subsamples, then the slope d log10(P_D/P_1O) / d log L with
log L proxy = -0.4 W_I.  Procedure fixed in docs/preregistration_p7_selection.md.
Fit per star: quadratic trend + 2 harmonics at f_D + sinusoid at f_1O; both
frequencies free within +-3 % of the catalogue (coarse grid on f_1O, then Nelder-Mead).
-> results/stage4_p7/refit.csv, slope.csv
"""
from pathlib import Path
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/stage4_p7"
LC = Path("/home/user/ogle/lmc/photI")


def basis(t, fD, f1, t0):
    X = [np.ones_like(t), (t - t0) / 1000, ((t - t0) / 1000) ** 2]
    for k in (1, 2):
        X += [np.cos(2 * np.pi * k * fD * t), np.sin(2 * np.pi * k * fD * t)]
    X += [np.cos(2 * np.pi * f1 * t), np.sin(2 * np.pi * f1 * t)]
    return np.array(X).T


def fit(row):
    f = LC / f"{row['id']}.dat"
    if not f.exists() or f.stat().st_size == 0:
        return None
    d = np.loadtxt(f, ndmin=2)
    if len(d) < 100:
        return None
    t, m = d[:, 0], d[:, 1]
    t0 = t.mean()
    fD0, f10 = 1 / row["P_D"], 1 / row["P_1O"]

    def chi(p):
        if abs(p[0]) > 0.03 or abs(p[1]) > 0.03:
            return 1e9
        X = basis(t, fD0 * (1 + p[0]), f10 * (1 + p[1]), t0)
        c, *_ = np.linalg.lstsq(X, m, rcond=None)
        return ((m - X @ c) ** 2).sum()

    grid = [(a, b) for a in np.linspace(-0.02, 0.02, 5) for b in np.linspace(-0.02, 0.02, 41)]
    p0 = min(grid, key=chi)
    r = minimize(chi, p0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-10, maxiter=500))
    return dict(id=row["id"], ident=row["ident"], W=row["W"], P_D_cat=row["P_D"], P_1O_cat=row["P_1O"],
                P_D=1 / (fD0 * (1 + r.x[0])), P_1O=1 / (f10 * (1 + r.x[1])), n=len(t),
                edge=bool(max(abs(r.x)) > 0.029))


def slope(W, lr, nboot=2000, seed=1):
    x = -0.4 * W
    b = np.polyfit(x, lr, 1)[0]
    rng = np.random.default_rng(seed)
    bs = [np.polyfit(x[i], lr[i], 1)[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(nboot))]
    return b, np.std(bs)


def verdict(b):
    if -0.30 <= b <= -0.08:
        return "PASS"
    if b > -0.05:
        return "FAIL"
    if b < -0.6:
        return "Saio-like"
    return "GREY"


def main():
    sub = pd.concat([pd.read_csv(OUT / "sub_selected_main.csv"), pd.read_csv(OUT / "sub_selected_alt.csv")])
    with Pool(8) as p:
        res = [r for r in p.map(fit, [r for _, r in sub.iterrows()], chunksize=20) if r]
    R = pd.DataFrame(res); R.to_csv(OUT / "refit.csv", index=False)
    rows = []
    for ident, g in R.groupby("ident"):
        for ver, gg in [("refit", g[~g.edge]), ("refit incl. edge", g)]:
            b, se = slope(gg.W.to_numpy(), np.log10(gg.P_D / gg.P_1O).to_numpy())
            rows.append(dict(ident=ident, version=ver, n=len(gg), slope=b, se=se, verdict=verdict(b)))
        b, se = slope(g.W.to_numpy(), np.log10(g.P_D_cat / g.P_1O_cat).to_numpy())
        rows.append(dict(ident=ident, version="catalogue (same stars)", n=len(g), slope=b, se=se, verdict=verdict(b)))
        full = pd.read_csv(OUT / ("selected_main.csv" if ident.startswith("main") else "selected_alt.csv"))
        b, se = slope(full.W.to_numpy(), np.log10(full.P_D / full.P_1O).to_numpy(), nboot=300)
        rows.append(dict(ident=ident, version="catalogue, all selected", n=len(full), slope=b, se=se, verdict=verdict(b)))
        # luminosity halves (curvature check): brighter / fainter than the RGB tip in W (W_TRGB ~ 11.5)
        for lab, m in [("W<11.5 (above tip)", g.W < 11.5), ("W>=11.5 (below tip)", g.W >= 11.5)]:
            gg = g[m & ~g.edge]
            if len(gg) > 50:
                b, se = slope(gg.W.to_numpy(), np.log10(gg.P_D / gg.P_1O).to_numpy())
                rows.append(dict(ident=ident, version="refit " + lab, n=len(gg), slope=b, se=se, verdict=verdict(b)))
    S = pd.DataFrame(rows); S.to_csv(OUT / "slope.csv", index=False)
    pd.set_option("display.width", 200)
    print(S.round(4).to_string(index=False))
    print("median |refit/catalogue - 1|: P_D %.4f, P_1O %.4f" % (np.median(abs(R.P_D / R.P_D_cat - 1)),
                                                                  np.median(abs(R.P_1O / R.P_1O_cat - 1))))


if __name__ == "__main__":
    main()
