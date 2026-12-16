"""Within-star test: does the per-visit [M/H] reading depend on brightness at the visit?
usage: analyze.py SAMPLE_PARQUET FIT_CSV EPOCH_ZIP_DIR OUTDIR
"""
import sys, glob, zipfile, io, json
import numpy as np, pandas as pd

T0 = 2455197.5
rng = np.random.default_rng(42)


def load_gaia(d):
    out = {}
    for z in glob.glob(f"{d}/*.zip"):
        try:
            zf = zipfile.ZipFile(z)
        except zipfile.BadZipFile:
            continue
        for n in zf.namelist():
            x = pd.read_csv(io.BytesIO(zf.read(n)), usecols=["source_id", "g_obs_time", "g_mag", "transit_proc_flags"])
            x = x.dropna(subset=["g_obs_time", "g_mag"]).sort_values("g_obs_time")
            if len(x) > 10:
                out[int(x.source_id.iloc[0])] = x
    return out


def interp_g(lc, t, maxgap=30.0):
    tt, gg = lc.g_obs_time.to_numpy(), lc.g_mag.to_numpy()
    i = np.searchsorted(tt, t)
    if i == 0 or i == len(tt):
        return np.nan
    if min(t - tt[i - 1], tt[i] - t) > maxgap or (tt[i] - tt[i - 1]) > 2 * maxgap:
        return np.nan
    return gg[i - 1] + (gg[i] - gg[i - 1]) * (t - tt[i - 1]) / (tt[i] - tt[i - 1])


def lsp_model(lc, P, t):
    """sinusoid + 1st harmonic at the LSP period; returns model(t)-mean and cycles of extrapolation"""
    tt, gg = lc.g_obs_time.to_numpy(), lc.g_mag.to_numpy()
    w = 2 * np.pi / P
    A = np.c_[np.ones_like(tt), np.sin(w * tt), np.cos(w * tt), np.sin(2 * w * tt), np.cos(2 * w * tt)]
    c = np.linalg.lstsq(A, gg, rcond=None)[0]
    a = np.r_[np.sin(w * t), np.cos(w * t), np.sin(2 * w * t), np.cos(2 * w * t)]
    ext = max(tt[0] - t, t - tt[-1], 0) / P
    return a @ c[1:], ext


def fe_slope(df, x="dG", y="mh_v", nboot=2000):
    d = df.dropna(subset=[x, y]).copy()
    d = d[d.groupby("APOGEE_ID")[x].transform("count") >= 2]
    d["xc"] = d[x] - d.groupby("APOGEE_ID")[x].transform("mean")
    d["yc"] = d[y] - d.groupby("APOGEE_ID")[y].transform("mean")
    d = d[d.groupby("APOGEE_ID").xc.transform(lambda v: np.ptp(v)) > 0.01]
    def sl(g):
        return (g.xc * g.yc).sum() / (g.xc ** 2).sum()
    if d.APOGEE_ID.nunique() < 5:
        return {"nstar": int(d.APOGEE_ID.nunique())}
    s0 = sl(d)
    ids = d.APOGEE_ID.unique()
    d["xy"] = d.xc * d.yc; d["xx"] = d.xc ** 2
    agg = d.groupby("APOGEE_ID")[["xy", "xx"]].sum().to_numpy()
    bs = []
    for _ in range(nboot):
        k = rng.integers(0, len(agg), len(agg))
        bs.append(agg[k, 0].sum() / agg[k, 1].sum())
    # null: shuffle x within star
    nul = []
    starts = np.r_[0, np.cumsum(d.groupby("APOGEE_ID", sort=False).size().to_numpy())]
    d = d.sort_values("APOGEE_ID", kind="stable")
    starts = np.r_[0, np.cumsum(d.groupby("APOGEE_ID").size().to_numpy())]
    xc0, yc0 = d.xc.to_numpy(), d.yc.to_numpy()
    for _ in range(300):
        xp = xc0.copy()
        for a, b in zip(starts[:-1], starts[1:]):
            xp[a:b] = rng.permutation(xp[a:b])
        nul.append((xp * yc0).sum() / (xp ** 2).sum())
    return dict(slope=s0, err=float(np.std(bs)), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
                null_sd=float(np.std(nul)), nstar=len(ids), nvisit=len(d))


def fe_quad(df, x="dG", y="mh_v", nboot=1000):
    """post-hoc: within-star quadratic y = a_i + s*x + q*x^2 (x centred on the Gaia median of the star).
    A linear s averages out over a cycle; only q*<x^2> can shift a time-averaged reading."""
    d = df.dropna(subset=[x, y]).copy()
    d = d[d.groupby("APOGEE_ID")[x].transform("count") >= 3]
    if d.APOGEE_ID.nunique() < 5:
        return {}
    Ms = []
    for _, g in d.groupby("APOGEE_ID"):
        xx = g[x].to_numpy(); yy = g[y].to_numpy()
        M = np.c_[xx - xx.mean(), xx ** 2 - (xx ** 2).mean(), yy - yy.mean()]
        Ms.append((M[:, :2].T @ M[:, :2], M[:, :2].T @ M[:, 2]))
    AA = np.array([m[0] for m in Ms]); AB = np.array([m[1] for m in Ms])
    c0 = np.linalg.solve(AA.sum(0), AB.sum(0))
    ids = d.APOGEE_ID.unique()
    bs = []
    for _ in range(nboot):
        k = rng.integers(0, len(AA), len(AA))
        bs.append(np.linalg.solve(AA[k].sum(0), AB[k].sum(0)))
    bs = np.array(bs)
    return dict(s=float(c0[0]), s_err=float(bs[:, 0].std()), q=float(c0[1]), q_err=float(bs[:, 1].std()), nstar=len(ids))


def fe_D(df, x="dG"):
    r = []
    for k, g in df.dropna(subset=[x]).groupby("APOGEE_ID"):
        if len(g) < 2:
            continue
        m = g[x].median()
        f, b = g[g[x] > m], g[g[x] <= m]
        if len(f) and len(b) and (f[x].mean() - b[x].mean()) > 0.03:
            r.append((f.mh_v.mean() - b.mh_v.mean(), f[x].mean() - b[x].mean()))
    r = np.array(r)
    if not len(r):
        return {}
    bs = [r[rng.integers(0, len(r), len(r)), 0].mean() for _ in range(2000)]
    return dict(D=float(r[:, 0].mean()), err=float(np.std(bs)), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)),
                mean_dG=float(r[:, 1].mean()), nstar=len(r))


def main(samp, fitcsv, ezip, outdir):
    s = pd.read_parquet(samp).drop_duplicates("APOGEE_ID").set_index("APOGEE_ID")
    v = pd.read_csv(fitcsv)
    v = v[~v.combined & (v.snr > 30) & (v.chi2r < 10)].copy()
    lcs = load_gaia(ezip)
    rows = []
    for r in v.itertuples():
        sid = int(s.loc[r.APOGEE_ID, "source_id"])
        lc = lcs.get(sid)
        if lc is None:
            continue
        t = r.jd - T0
        med = lc.g_mag.median()
        dg = interp_g(lc, t) - med
        P = s.loc[r.APOGEE_ID, "p_dom"]
        ml, ext = (lsp_model(lc, P, t) if np.isfinite(P) and P > 0 else (np.nan, np.inf))
        rows.append(dict(APOGEE_ID=r.APOGEE_ID, grp=s.loc[r.APOGEE_ID, "grp"], jd=r.jd, mh_v=r.mh_v, teff_v=r.teff_v,
                         dG=dg, dG_lsp=ml if ext < 1.5 else np.nan, amp=s.loc[r.APOGEE_ID, "amp_lsp"]))
    d = pd.DataFrame(rows)
    d.to_csv(f"{outdir}/visits_with_brightness.csv", index=False)
    res = {"n_lc": len(lcs)}
    for grp in ["lsp", "ctl"]:
        g = d[d.grp == grp]
        res[grp] = dict(mh_vs_dG=fe_slope(g, "dG"), teff_vs_dG=fe_slope(g, "dG", "teff_v", 300),
                        D=fe_D(g, "dG"), quad=fe_quad(g, "dG"))
        if grp == "lsp":
            res[grp]["mh_vs_dGlsp"] = fe_slope(g, "dG_lsp")
            res[grp]["D_lsp"] = fe_D(g, "dG_lsp")
            res[grp]["quad_lsp"] = fe_quad(g, "dG_lsp")
            res[grp]["teff_vs_dGlsp"] = fe_slope(g, "dG_lsp", "teff_v", 300)
            big = g[g.amp > 0.1]
            res[grp]["mh_vs_dG_bigamp"] = fe_slope(big, "dG")
    json.dump(res, open(f"{outdir}/visit_test.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:5])
