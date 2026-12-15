"""Stage 3 / step 1: run the uniform LSP detector (lspml.lspdetect) on every OGLE-III LPV with
M_I < -2.5 in the LMC and SMC. D band = galaxy's own sequence-D ridge (log P vs M_I, from the
catalogue LSP stars) +- 3 sigma. Cached per galaxy in chunks so it can be restarted.
Output: OUT/detect_{g}.csv.gz
Usage: python 01_detect.py [lmc|smc] [--degrade]   (--degrade: LMC light curves with extra
Gaussian noise so that each star has the photometric error it would have at the SMC distance)"""
import argparse
from multiprocessing import Pool
from common import *
from lspml.lspdetect import detect

# median per-point error vs I (from 1500 light curves per galaxy, see docs/stage3_mc_report.md)
EGRID_I = np.array([13.25, 13.75, 14.25, 14.75, 15.25, 15.75, 16.25, 16.75, 17.25])
EGRID = {"lmc": np.array([.005, .006, .006, .006, .006, .007, .008, .009, .0105]),
         "smc": np.array([.006, .006, .006, .006, .006, .007, .008, .0095, .011])}


def job(a):
    g, sid, MI, lo, hi, degrade, seed = a
    t, m, e = lightcurve(g, sid)
    if degrade:
        rng = np.random.default_rng(seed)
        I_l = MI + DM["lmc"] + AI["lmc"]
        I_s = MI + DM["smc"] + AI["smc"]
        el = np.interp(I_l, EGRID_I, EGRID["lmc"]); es = np.interp(I_s, EGRID_I, EGRID["smc"])
        add = np.sqrt(max(es ** 2 - el ** 2, 0)) * (e / np.median(e))
        m = m + rng.normal(0, 1, len(m)) * add
    r = detect(t, m, e, (lo, hi))
    r["id"] = sid
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("galaxy")
    ap.add_argument("--degrade", action="store_true")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--frac", type=float, default=1.0, help="random subsample (used for --degrade)")
    a = ap.parse_args()
    g = a.galaxy
    df = catalogue(g)
    c, s = d_ridge(df)
    S = df[df.MI < -2.5]
    if a.frac < 1:
        S = S.sample(frac=a.frac, random_state=7)
    S = S.reset_index(drop=True)
    lo, hi = dband(c, s, S.MI.to_numpy())
    tag = f"{g}{'_degr' if a.degrade else ''}"
    cache = OUT / "cache" / tag
    cache.mkdir(parents=True, exist_ok=True)
    CH = 2000
    with Pool(a.nproc) as pool:
        for k in range(0, len(S), CH):
            f = cache / f"{k:06d}.csv"
            if f.exists():
                continue
            jobs = [(g, S.id[i], S.MI[i], lo[i], hi[i], a.degrade, i) for i in range(k, min(k + CH, len(S)))]
            pd.DataFrame(pool.map(job, jobs, chunksize=20)).to_csv(f, index=False)
            print(tag, k, flush=True)
    R = pd.concat([pd.read_csv(f) for f in sorted(cache.glob("*.csv"))])
    R = S[["id", "galaxy", "I", "V", "MI", "type", "sp", "lsp_flag", "ell_flag", "field", "dbno", "P1", "A1"]].merge(R, on="id")
    R.to_csv(OUT / f"detect_{tag}.csv.gz", index=False)
    print(tag, "done", len(R), "detected", R.det.mean())


if __name__ == "__main__":
    main()
