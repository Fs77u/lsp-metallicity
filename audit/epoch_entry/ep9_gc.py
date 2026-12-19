"""EP3 (PREREGISTRATION_EP3.md): GC member giants classified from DR4 epoch photometry.
Usage: python ep9_gc.py GC_SAMPLE.parquet LCDIR OUT.json"""
import json, sys, glob
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import ep2_classify as E  # noqa: E402
from ep6_rednoise import ou  # noqa: E402
from auditlib.lspclass import eq10  # noqa: E402
from auditlib.logit import fit_logit  # noqa: E402
s = pd.read_parquet(sys.argv[1]); out = {"sample": int(len(s))}
R = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(sys.argv[2] + "/b*.parquet"))]); rows = []
for sid, d in R.groupby("source_id"):
    r = E.one(int(sid), d[["source_id", "g_obs_time", "g_flux", "g_flux_error"]])
    if not r.get("ok"):
        rows.append(r); continue
    P = [r.get(f"P{i}") for i in (1, 2, 3)]; A = [r.get(f"A{i}") for i in (1, 2, 3)]
    A = np.array(A, float); P = np.array(P, float); ok = np.isfinite(A)
    y = 0.0; yc = 0.0
    if ok.any():
        i = int(np.nanargmax(np.where(ok, A, -np.inf))); y = float(eq10(P[i], A[i]))
        if y:
            f = 1 / P[i]; alias = abs(f - 1 / 365.25) < 2e-4 or abs(f - 2 / 365.25) < 2e-4
            rr = d[np.isfinite(d.rp_obs_time) & np.isfinite(d.rp_flux) & (d.rp_flux > 0) & np.isfinite(d.rp_flux_error) & (d.rp_flux_error > 0)]
            conf = False
            if len(rr) >= 20:
                t = rr.rp_obs_time.to_numpy(float); m = -2.5 * np.log10(rr.rp_flux.to_numpy(float)); e = np.clip(1.0857 * rr.rp_flux_error.to_numpy(float) / rr.rp_flux.to_numpy(float), 1e-3, None)
                X = np.vstack([np.ones_like(t), np.sin(2 * np.pi * t / P[i]), np.cos(2 * np.pi * t / P[i])]).T; w = 1 / e
                c, *_ = np.linalg.lstsq(X * w[:, None], m * w, rcond=None); chi2r = float(np.sum(((m - X @ c) * w) ** 2) / max(len(t) - 3, 1))
                cov = np.linalg.inv((X * w[:, None]).T @ (X * w[:, None])) * max(chi2r, 1); a = float(np.hypot(c[1], c[2]))
                sa = float(np.sqrt((c[1] ** 2 * cov[1, 1] + c[2] ** 2 * cov[2, 2] + 2 * c[1] * c[2] * cov[1, 2]) / a ** 2)) if a > 0 else np.inf
                conf = (a > 3 * sa) and (0.3 <= a / A[i] <= 1.5)
            yc = float(conf and not alias and P[i] < 1500)
    # red-noise control (tau=300 d)
    dd = d[np.isfinite(d.g_flux) & (d.g_flux > 0) & np.isfinite(d.g_flux_error) & (d.g_flux_error > 0)].sort_values("g_obs_time")
    t = dd.g_obs_time.to_numpy(float); m = -2.5 * np.log10(dd.g_flux.to_numpy(float)); e = np.clip(1.0857 * dd.g_flux_error.to_numpy(float) / dd.g_flux.to_numpy(float), 1e-3, None)
    rng = np.random.default_rng(int(sid) % 2**32); ys = 0.0
    fr, am, _ = E.prewhiten(t, ou(t, float(np.std(m)), 300.0, rng) + rng.normal(0, e), e)
    if fr:
        k = int(np.argmax(am)); ys = float(eq10(1 / fr[k], am[k]))
    rows.append(dict(r, y=y, y_clean=yc, y_sim=ys))
C = pd.DataFrame(rows); out["light curves"] = int(len(C)); C = C[C.ok == True]  # noqa: E712
d = s.merge(C[["source_id", "y", "y_clean", "y_sim", "n_used"]], on="source_id"); out["analysed"] = int(len(d)); out["clusters"] = int(d.cluster.nunique())
def design(D):
    edges = np.arange(-5.0, -2.0 + 1e-9, 0.5); lab = np.clip(np.digitize(D.M_RP, edges) - 1, 0, len(edges) - 2)
    X = [np.ones(len(D))] + [(lab == j).astype(float) for j in range(1, len(edges) - 1)] + [D.feh.to_numpy(float)]
    return np.column_stack(X)
def beta(D, y):
    r = fit_logit(design(D), D[y].to_numpy(float)); return float(r.beta[-1]), float(np.sqrt(r.cov[-1, -1]))
def boot(D, y, n=2000):
    rng = np.random.default_rng(3); cl = D.cluster.unique(); G = {c: D[D.cluster == c] for c in cl}; bs = []
    for _ in range(n):
        bb = pd.concat([G[c] for c in rng.choice(cl, len(cl))], ignore_index=True)
        try:
            bs.append(beta(bb, y)[0])
        except Exception:  # noqa: BLE001
            pass
    bs = np.array(bs); bs = bs[np.isfinite(bs) & (np.abs(bs) < 20)]
    return [float(np.std(bs)), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), int(len(bs))]
for y in ("y", "y_clean", "y_sim"):
    b, se = beta(d, y); bt = boot(d, y)
    out[y] = {"frac": float(d[y].mean()), "n_pos": int(d[y].sum()), "beta": b, "se_model": se, "se_boot": bt[0], "boot95": bt[1:3]}
    lo, hi = bt[1], bt[2]
    out[y]["rule"] = "supports" if hi < 0 else ("does not support" if lo > -0.3 else "grey")
for lab, sub in [("[Fe/H]<=-1.5", d.feh <= -1.5), ("[Fe/H]>-1.5", d.feh > -1.5)]:
    out[f"fractions y / y_clean / y_sim, {lab}"] = [float(d.y[sub].mean()), float(d.y_clean[sub].mean()), float(d.y_sim[sub].mean()), int(sub.sum())]
C.to_parquet(sys.argv[3].replace(".json", "_cls.parquet"))
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
