"""Per-visit [M/H] (and Teff) from APOGEE DR17 apStar files with a quadratic
Cannon-style model trained on the combined spectra of the same LPV sample.
usage: fit_visits.py SAMPLE_PARQUET APSTAR_DIR OUT_CSV
"""
import sys, glob, os
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.ndimage import percentile_filter
from scipy.optimize import least_squares

NPIX = 8575
CHIPS = [(322, 3242), (3648, 6048), (6412, 8306)]  # pixels with data per detector


def norm(f, e, m):
    good = (m & 0b0000000011111111) == 0  # drop flagged pixels (bad/sat/etc.)
    good &= np.isfinite(f) & (f > 0) & np.isfinite(e) & (e > 0)
    fn = np.full(NPIX, np.nan); en = np.full(NPIX, np.nan)
    for a, b in CHIPS:
        x = np.where(good[a:b], f[a:b], np.nan)
        if np.isfinite(x).sum() < 500:
            continue
        xf = pd.Series(x).interpolate(limit_direction="both").to_numpy()
        c = percentile_filter(xf, 90, size=151)
        fn[a:b] = x / c; en[a:b] = e[a:b] / c
    return fn, en


def read(path):
    with fits.open(path) as h:
        f, e, m = h[1].data, h[2].data, h[3].data
        hd = h[0].header
        nv = hd.get("NVISITS", 1)
        if f.ndim == 1:
            f, e, m = f[None], e[None], m[None]
        comb = norm(f[0], e[0], m[0])
        vis = []
        rows = range(2, 2 + nv) if nv > 1 else [0]
        for k, r in enumerate(rows, 1):
            jd = hd.get(f"JD{k}")
            snr = hd.get(f"SNRVIS{k}")
            vis.append((jd, snr, *norm(f[r], e[r], m[r])))
    return comb, vis


def design(t, g, mh):
    t = (t - 3800) / 300; g = (g - 0.8) / 0.5; mh = (mh + 0.6) / 0.3
    return np.stack([np.ones_like(t), t, g, mh, t * t, g * g, mh * mh, t * g, t * mh, g * mh], -1)


def main(samp, d, out):
    s = pd.read_parquet(samp).dropna(subset=["TEFF", "LOGG", "M_H"])
    s = s.drop_duplicates("APOGEE_ID").set_index("APOGEE_ID")
    files = {}
    for p in sorted(glob.glob(f"{d}/*apStar-dr17-*.fits"), key=os.path.getsize):
        b = os.path.basename(p)
        files[b.split("apStar-dr17-")[1][:-5]] = (b.split("_")[0], p)  # largest file (most visits) wins
    rows = []
    for tel in sorted({t for t, _ in files.values()}):
        rows += fit_tel(s, {a: p for a, (t, p) in files.items() if t == tel}, tel)
    pd.DataFrame(rows).to_csv(out, index=False)


def fit_tel(s, files, tel):
    data = {}
    for aid, p in files.items():
        if aid in s.index:
            try:
                data[aid] = read(p)
            except Exception as ex:
                print("skip", aid, ex)
    ids = list(data)
    if len(ids) < 60:
        print(tel, "too few stars", len(ids)); return []
    F = np.array([data[a][0][0] for a in ids]); E = np.array([data[a][0][1] for a in ids])
    lab = s.loc[ids, ["TEFF", "LOGG", "M_H"]].to_numpy(float)
    X = design(*lab.T)
    theta = np.zeros((NPIX, X.shape[1])); scat = np.full(NPIX, np.nan)
    for j in range(NPIX):
        ok = np.isfinite(F[:, j])
        if ok.sum() < 3 * X.shape[1]:
            continue
        w = 1 / (E[ok, j] ** 2 + 0.01 ** 2)
        A = X[ok] * np.sqrt(w)[:, None]
        theta[j] = np.linalg.lstsq(A, F[ok, j] * np.sqrt(w), rcond=None)[0]
        r = F[ok, j] - X[ok] @ theta[j]
        scat[j] = max(np.sqrt(max(np.median(r ** 2) - np.median(E[ok, j] ** 2), 0)), 0.005)
    use = np.isfinite(scat) & (scat < 0.05)
    print(tel, "pixels used", use.sum(), "train stars", len(ids), flush=True)
    rows = []
    for a in ids:
        g = s.loc[a, "LOGG"]
        for (jd, snr, f, e) in [(None, None, *data[a][0])] + data[a][1]:
            ok = use & np.isfinite(f)
            if ok.sum() < 2000:
                continue
            sig = np.sqrt(e[ok] ** 2 + scat[ok] ** 2)
            def res(p):
                return (f[ok] - design(np.array([p[0]]), np.array([g]), np.array([p[1]]))[0] @ theta[ok].T) / sig
            r = least_squares(res, [s.loc[a, "TEFF"], s.loc[a, "M_H"]], x_scale=[100, 0.1])
            try:
                cov = np.linalg.inv(r.jac.T @ r.jac) * max(np.mean(r.fun ** 2), 1)
                err = np.sqrt(np.diag(cov))
            except np.linalg.LinAlgError:
                err = [np.nan, np.nan]
            rows.append(dict(APOGEE_ID=a, tel=tel, jd=jd, snr=snr, combined=jd is None, teff_v=r.x[0], mh_v=r.x[1],
                             teff_e=err[0], mh_e=err[1], chi2r=np.mean(r.fun ** 2), npix=ok.sum()))
    return rows


if __name__ == "__main__":
    main(*sys.argv[1:4])
