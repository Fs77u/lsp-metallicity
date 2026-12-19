"""Round 3 (PREREG3.md): H15 (amplitude-dependent metallicity bias) and H17. Usage: python run_round3.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from stats import slope, field_slope, verdict, labels
rng = np.random.default_rng(7)
G0 = c.gc(); G = G0[(G0.Ap > 0) & np.isfinite(G0.MKs) & np.isfinite(G0.col0)].copy()
F0 = c.field(); F = F0[(F0.Ap > 0) & np.isfinite(F0.col0)].copy()
xp = pd.read_parquet(c.D / "xp.parquet").drop_duplicates("source_id")
G = G.merge(xp[["source_id", "mh_xgboost"]], on="source_id", how="left"); F = F.merge(xp[["source_id", "mh_xgboost"]], on="source_id", how="left")
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet").sort_values("SNR", ascending=False).drop_duplicates("source_id")
G = G.merge(s[["source_id", "FE_H", "FE_H_FLAG"]], on="source_id", how="left")
for D in (G, F): D["lA"] = np.log10(D.Ap); D["lP"] = np.log10(D.P_puls)


def b_req(dd, fecol):
    dd = dd.dropna(subset=[fecol, "MKs", "col0", "lA"])
    lab = labels(dd, "MKs", "f_ks"); X = np.column_stack([pd.get_dummies(lab).to_numpy(float), dd.col0.to_numpy(float)])
    r = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]  # noqa: E731
    fe, la = r(dd[fecol].to_numpy(float)), r(dd.lA.to_numpy(float))
    bs = []
    for _ in range(1000):
        i = rng.integers(0, len(fe), len(fe)); bs.append(np.mean(fe[i] * la[i]) / np.var(la[i]))
    return {"n": int(len(dd)), "b_req": float(np.mean(fe * la) / np.var(la)), "se": float(np.std(bs, ddof=1))}


def within_gc(dd, fecol):
    dd = dd.dropna(subset=[fecol]).copy()
    cnt = dd.cluster.value_counts(); dd = dd[dd.cluster.isin(cnt[cnt >= 2].index)]
    cl = sorted(dd.cluster.unique())
    def fit(d):
        Fx = np.column_stack([(d.cluster == k).to_numpy(float) for k in cl])
        X = np.column_stack([Fx, d.MKs, d.col0, d.lA]); return np.linalg.lstsq(X, d[fecol].to_numpy(float), rcond=None)[0][-1]
    b = fit(dd); idx = {k: np.where(dd.cluster.to_numpy() == k)[0] for k in cl}; bs = []
    for _ in range(1000):
        pick = rng.choice(cl, len(cl)); d = pd.concat([dd.iloc[idx[k]] for k in pick])
        # relabel duplicates so fixed effects stay per draw
        d = d.assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
        clb = sorted(d.cluster.unique()); Fx = np.column_stack([(d.cluster == k).to_numpy(float) for k in clb])
        X = np.column_stack([Fx, d.MKs, d.col0, d.lA]); bs.append(np.linalg.lstsq(X, d[fecol].to_numpy(float), rcond=None)[0][-1])
    return {"n": int(len(dd)), "n_cl": int(len(cl)), "b_gc": float(b), "se": float(np.std(bs, ddof=1))}


def v15(bg, br):
    b, s, q = bg["b_gc"], bg["se"], br["b_req"]
    if b < 0 and b / s <= -2 and abs(b) >= 0.5 * abs(q): return "SUPPORTED"
    if b >= 0 or (b - 2 * s) > 0.5 * q: return "REFUTED"
    return "INCONCLUSIVE"


out = {}
# APOGEE b_req from the APOGEE field sample (built as in round 2)
import run_round2_apogee as ra  # noqa: E402
A = ra.apogee(); A["lA"] = np.log10(A.Ap)
out["V15a"] = {"b_req_APOGEE": b_req(A, "FE"), "within_GC_APOGEE": within_gc(G[G.FE_H_FLAG == 0].rename(columns={}), "FE_H")}
out["V15a"]["verdict"] = v15(out["V15a"]["within_GC_APOGEE"], out["V15a"]["b_req_APOGEE"])
out["V15b"] = {"b_req_XP_field": b_req(F, "mh_xgboost"), "b_req_spec_field": {sv: b_req(F[F.sv == sv], "FE") for sv in ("GALAH", "DR19")},
               "within_GC_XP": within_gc(G, "mh_xgboost")}
out["V15b"]["verdict"] = v15(out["V15b"]["within_GC_XP"], out["V15b"]["b_req_XP_field"])
# H17
GK = dict(y="Ap", lum="MKs", kind="gc_free"); FK = dict(y="Ap", lum="MKs", kind="f_ks")
g, f = G[np.isfinite(G.lP)], F[np.isfinite(F.lP)]
gb, fb = slope(g, **GK), field_slope(f, **FK); gv, fv = slope(g, **dict(GK, covs=("col0", "lP"))), field_slope(f, **dict(FK, covs=("col0", "lP")))
Dv, sv = gv["slope"] - fv["comb"]["slope"], float(np.hypot(gv["se"], fv["comb"]["se"])); Db = gb["slope"] - fb["comb"]["slope"]
out["V17 K + colour + logP"] = {"base": {"gc": gb, "field": fb}, "variant": {"gc": gv, "field": fv, "Delta": [Dv, sv]}, "R": float(1 - Dv / Db)}
fF = fv["comb"]
out["V17 K + colour + logP"]["verdict"] = ("SUPPORTED" if abs(Dv) < 2 * sv and abs(fF["slope"]) < 0.1 else
    "REFUTED" if (Dv / sv >= 3 or fF["slope"] / fF["se"] <= -3 and fF["slope"] < -0.1) else "grey")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float)[:4000])
