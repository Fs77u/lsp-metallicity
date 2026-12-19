"""EP2 red-noise false-positive calibration on non-members (PREREGISTRATION_EP2.md).
Usage: python ep6_rednoise.py LCDIR TABLE.parquet OUT.json [NPROC]"""
import json, sys, glob
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ep2_classify import prewhiten  # noqa: E402
from auditlib.lspclass import eq10  # noqa: E402
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
TAUS = (100.0, 300.0, 1000.0)
if __name__ == "__main__":  # importable (ep9 uses ou) without loading the table
    T = pd.read_parquet(sys.argv[2]); NM = set(T.gaiadr3_source_id[T.score_lpv.isna()].astype("int64"))
else:
    NM = set()

def ou(t, sigma, tau, rng):
    x = np.empty(len(t)); x[0] = rng.normal(0, sigma)
    for i in range(1, len(t)):
        a = np.exp(-(t[i] - t[i - 1]) / tau); x[i] = a * x[i - 1] + rng.normal(0, sigma * np.sqrt(1 - a * a))
    return x

def work(f):
    d = pd.read_parquet(f); rows = []
    for sid, dd in d.groupby("source_id"):
        sid = int(sid)
        if sid not in NM:
            continue
        rng = np.random.default_rng(sid % (2**32))
        dd = dd[np.isfinite(dd.g_obs_time) & np.isfinite(dd.g_flux) & (dd.g_flux > 0) & np.isfinite(dd.g_flux_error) & (dd.g_flux_error > 0)].sort_values("g_obs_time")
        if len(dd) < 20:
            continue
        t = dd.g_obs_time.to_numpy(float); m = -2.5 * np.log10(dd.g_flux.to_numpy(float))
        e = np.clip(1.0857 * dd.g_flux_error.to_numpy(float) / dd.g_flux.to_numpy(float), 1e-3, None)
        sig = float(np.std(m)); r = {"source_id": sid, "sig": sig}
        for tau in TAUS:
            y = ou(t, sig, tau, rng) + rng.normal(0, e)
            fr, am, _ = prewhiten(t, y, e)
            if fr:
                i = int(np.argmax(am)); r[f"y{int(tau)}"] = float(eq10(1 / fr[i], am[i]))
            else:
                r[f"y{int(tau)}"] = 0.0
        rows.append(r)
    return rows

if __name__ == "__main__":
    files = sorted(glob.glob(sys.argv[1] + "/b*.parquet")); npr = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    with Pool(npr) as p:
        S = pd.DataFrame([r for rr in p.map(work, files) for r in rr])
    d = T.merge(S, left_on="gaiadr3_source_id", right_on="source_id", suffixes=("", "_s")); d["mag"] = d.gmag.astype(float)
    out = {"n": int(len(d)), "observed non-member LSP-dom fraction": float(d.y.mean())}
    lab = lum_bins(d.MKs.to_numpy(float), 0.25, -9.0, None, 30)
    X, n, _ = design(d, ["FE", "mag", "logn"], bins=lab)
    for tau in TAUS:
        yy = d[f"y{int(tau)}"].to_numpy(float); r = fit_logit(X, yy, n); b, se = r.coef("FE")
        out[f"tau {int(tau)} d"] = {"FPR": float(yy.mean()), "beta_sim": b, "se": se}
    r = fit_logit(X, d.y.to_numpy(float), n); out["observed beta, same stars"] = list(r.coef("FE"))
    bad = any(out[f"tau {int(t)} d"]["beta_sim"] <= -0.15 or out[f"tau {int(t)} d"]["FPR"] >= 0.5 * 0.346 for t in TAUS)
    out["R2"] = "not interpretable as LSP occurrence" if bad else "red noise does not explain the non-member slope"
    S.to_parquet(sys.argv[3].replace(".json", "_sims.parquet"))
    json.dump(out, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
