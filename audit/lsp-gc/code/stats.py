"""Run all pre-registered variants V1-V10 (PREREG.md). Usage: python run_prereg.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
NB = 1000; rng = np.random.default_rng(2026)


def labels(dd, lum, kind):
    v = dd[lum].to_numpy(float)
    if kind == "gc_rp":
        return c.lum_bins(v, 0.5, -5.0, -2.0, min_count=15)
    if kind == "gc_free":
        return c.lum_bins(v, 0.5, np.floor(np.nanmin(v)), np.ceil(np.nanmax(v)), min_count=15)
    if kind == "f_ks":
        return np.unique(np.digitize(v, c.EDGES), return_inverse=True)[1]
    if kind == "f_free05":
        return c.lum_bins(v, 0.5, np.floor(np.nanmin(v)), np.ceil(np.nanmax(v)), min_count=15)
    if kind == "f_free025":
        return c.lum_bins(v, 0.25, np.floor(np.nanmin(v)), np.ceil(np.nanmax(v)), min_count=15)
    raise ValueError(kind)


def ols(dd, y, lum, kind, covs=()):
    lab = labels(dd, lum, kind)
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), dd.FE.to_numpy(float)] + [dd[k].to_numpy(float) for k in covs])
    Y = np.log10(dd[y].to_numpy(float))
    return X, Y


def slope(dd, y="Ap", lum="M_RP", kind="gc_rp", covs=(), extra=None):
    dd = dd.dropna(subset=[y, lum, "FE", *covs]); dd = dd[dd[y] > 0]
    if len(dd) < 30:
        return {"n": int(len(dd)), "slope": np.nan, "se": np.nan, "note": "fewer than 30 stars"}
    X, Y = ols(dd, y, lum, kind, covs); nd = X.shape[1] - 1 - len(covs)
    b = np.linalg.lstsq(X, Y, rcond=None)[0]
    g = dd.grp.to_numpy(); ug = np.unique(g); idx = {u: np.where(g == u)[0] for u in ug}
    bs, bc = [], []
    for _ in range(NB):
        s = np.concatenate([idx[u] for u in rng.choice(ug, len(ug))])
        bb = np.linalg.lstsq(X[s], Y[s], rcond=None)[0]; bs.append(bb[nd]); bc.append(bb[nd + 1:])
    r = {"n": int(len(dd)), "n_grp": int(len(ug)), "slope": float(b[nd]), "se": float(np.std(bs, ddof=1))}
    for i, k in enumerate(covs):
        r[f"coef_{k}"] = [float(b[nd + 1 + i]), float(np.std([x[i] for x in bc], ddof=1))]
    return r


def field_slope(F, **kw):
    out = {sv: slope(F[F.sv == sv], **kw) for sv in ("GALAH", "DR19")}
    ok = [r for r in out.values() if np.isfinite(r["slope"])]
    w = np.array([1 / r["se"] ** 2 for r in ok]); s = np.array([r["slope"] for r in ok])
    out["comb"] = {"slope": float((w * s).sum() / w.sum()), "se": float(w.sum() ** -0.5), "n": int(sum(r["n"] for r in ok))}
    return out


def delta(g, f):
    d = g["slope"] - f["comb"]["slope"]; return d, float(np.hypot(g["se"], f["comb"]["se"]))


def verdict(R, D, sD):
    if not np.isfinite(R): return "not computed"
    if R >= 0.5 and abs(D) < 2 * sD: return "MAIN CAUSE"
    if R >= 0.2: return "PARTIAL"
    return "NOT A CAUSE"


def compare(name, G, F, gkw_base, fkw_base, gkw_var, fkw_var):
    gb, fb = slope(G, **gkw_base), field_slope(F, **fkw_base)
    gv, fv = slope(G, **gkw_var), field_slope(F, **fkw_var)
    Db, sb = delta(gb, fb); Dv, sv = delta(gv, fv)
    R = 1 - Dv / Db if np.isfinite(Dv) else np.nan
    return {"name": name, "base": {"gc": gb, "field": fb, "Delta": [Db, sb]}, "variant": {"gc": gv, "field": fv, "Delta": [Dv, sv]},
            "R": float(R), "verdict": verdict(R, Dv, sv)}


