"""S4 (template BIC test) and S5 (colour test) on real Gaia DR4 epoch photometry, as pre-registered."""
import numpy as np, pandas as pd, glob, os, sys
from numpy.linalg import lstsq
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "scripts")
src = open("scripts/sim.py").read()
exec(src[src.index("def bic_fits"):src.index("def stats")])  # identical template code as the simulation

pop = pd.concat([pd.read_parquet(f) for f in glob.glob("data/incl_*.parquet")])
pop["gb"] = np.floor(pop.phot_g_mean_mag * 2) / 2
pop["sig1"] = pop.phot_g_mean_flux_error * np.sqrt(pop.phot_g_n_obs) / pop.phot_g_mean_flux
fl = pop.groupby("gb").sig1.quantile(.25)
def sig_fov(g): return np.interp(g, fl.index.values + .25, fl.values) / 3.0

def one(f):
    try: return _one(f)
    except Exception as ex: return dict(source_id=int(os.path.basename(f)[:-4]), status='error')

def _one(f):
    sid = int(os.path.basename(f)[:-4])
    try:
        d = pd.read_csv(f)
    except Exception:
        return dict(source_id=sid, status="unreadable")
    g = d[np.isfinite(d.g_flux) & (d.g_flux > 0)].sort_values("g_obs_time")
    if len(g) < 20: return dict(source_id=sid, status="few_epochs", N=len(g))
    t = g.g_obs_time.values; F = g.g_flux.values
    med = np.median(F); y = F/med - 1
    gm = -2.5*np.log10(med) + 25.6874
    e = np.maximum(g.g_flux_error.values/med, sig_fov(gm))
    b, p5 = bic_fits(t, y, e)
    alt = {k: b[k] for k in ("M0", "M1", "M2", "M3", "M4")}
    best_alt = min(alt, key=alt.get); dbic = alt[best_alt] - b["M5"]
    out = dict(source_id=sid, status="ok", N=len(g), Gmed=gm, dbic=dbic, best_alt=best_alt)
    if p5 is None: return out | dict(s4=False)
    t0, tau, c0, A = p5
    x = np.where(t >= t0, np.exp(-(t - t0)/tau), 0.0)
    peak = A*x.max(); nhigh = int((A*x > 3*np.median(e)).sum())
    s4 = (dbic > 10) and (15 <= tau*np.log(2) <= 3000) and (peak >= 3*np.median(e))
    out |= dict(t0=t0, t_half=tau*np.log(2), A=A, peak=peak, peak_sig=peak/np.median(e), n_high=nhigh,
                t_first=t[0], t_last=t[-1], s4=s4)
    # S5 colour: same shape, fitted amplitude in BP and RP relative to G
    res = {}
    for bnd in ("bp", "rp"):
        h = d[np.isfinite(d[f"{bnd}_flux"]) & (d[f"{bnd}_flux"] > 0)]
        if len(h) < 15: res[bnd] = (np.nan, np.nan); continue
        tb = h[f"{bnd}_obs_time"].values; Fb = h[f"{bnd}_flux"].values; mb = np.median(Fb)
        yb = Fb/mb - 1
        eb = np.maximum(h[f"{bnd}_flux_error"].values/mb, np.std(yb[:]) * 0 + 1e-4)
        # empirical floor: robust scatter of points where the template is ~0
        xb = np.where(tb >= t0, np.exp(-(tb - t0)/tau), 0.0)
        quiet = xb < 0.05
        if quiet.sum() > 8: eb = np.maximum(eb, 1.4826*np.median(np.abs(yb[quiet] - np.median(yb[quiet]))))
        X = np.c_[np.ones(len(tb)), xb] / eb[:, None]
        p, *_ = lstsq(X, yb/eb, rcond=None); cov = np.linalg.inv(X.T @ X)
        res[bnd] = (p[1]/A, np.sqrt(cov[1, 1])/A)
    (aB, eB), (aR, eR) = res["bp"], res["rp"]
    if np.isfinite(aB) and np.isfinite(aR) and aB + 2*eB < 1 and aR - 2*eR > 1: s5 = "redder"
    elif np.isfinite(aB) and aB - 2*eB > 1: s5 = "bluer"
    else: s5 = "inconclusive"
    return out | dict(aBP=aB, eBP=eB, aRP=aR, eRP=eR, s5=s5)

if __name__ == "__main__":
    fs = sorted(glob.glob("data/lc/*.csv"))
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(one, fs, chunksize=20))
    r = pd.DataFrame(rows); r.to_parquet("data/lc_results.parquet")
    print(r.status.value_counts().to_string()); ok = r[r.status == "ok"]
    print("S4 pass", int(ok.s4.sum()), "of", len(ok))
    print(ok[ok.s4].s5.value_counts().to_string())
