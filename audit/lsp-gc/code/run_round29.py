"""Round 29 (PREREG29.md): ASPCAP amplitude effect at matched luminosity, Milky Way vs MC."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
import run_round2_apogee as ra
rng = np.random.default_rng(2929)
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]
sys.argv = ["x", "/tmp/_r11i.json"]; q = runpy.run_path("run_round11.py")["q"].merge(ann, on="source_id", how="left"); q = q[q.mh_gspspec_ann.notna()].copy()
A = ra.apogee().merge(ann, on="source_id", how="left"); A = A[A.mh_gspspec_ann.notna()].copy(); A["FE_H"] = A.FE; A["smc"] = 0.0
def fit(d, gal):
    d = d.dropna(subset=["col0", "P_puls", "Ap"]).copy(); d = d[d.Ap > 0]
    if len(d) < 30: return {"n": int(len(d))}
    X = np.column_stack([np.ones(len(d)), d.col0, np.log10(d.P_puls)] + ([d.smc] if gal else []) + [np.log10(d.Ap)]); Y = (d.FE_H - d.mh_gspspec_ann).to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]; bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
    return {"n": int(len(d)), "b": float(b), "se": float(np.std(bs, ddof=1))}
lo, hi = -9.0, -7.5
mw, mc = fit(A[(A.MKs > lo) & (A.MKs < hi)], False), fit(q[(q.MKs > lo) & (q.MKs < hi)], True)
d = mw["b"] - mc["b"]; sd = float(np.hypot(mw["se"], mc["se"]))
out = {"range": [lo, hi], "MW": mw, "MC": mc, "MW - MC": [d, sd, d / sd], "verdict": "AGREE" if abs(d) < 2 * sd else ("DIFFER" if abs(d) > 3 * sd else "grey"), "bins": {}}
for a in np.arange(lo, hi, 0.5):
    out["bins"][f"{a:.1f}..{a + 0.5:.1f}"] = {"MW": fit(A[(A.MKs > a) & (A.MKs < a + 0.5)], False), "MC": fit(q[(q.MKs > a) & (q.MKs < a + 0.5)], True)}
json.dump(out, open("/mnt/project-files/lsp-gc/results/round29_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
