"""Round 27 (PREREG27.md): luminosity/metallicity dependence of the ASPCAP amplitude effect; prediction for the MC."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
import run_round2_apogee as ra
rng = np.random.default_rng(2727)
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]
sys.argv = ["x", "/tmp/_r11g.json"]; q = runpy.run_path("run_round11.py")["q"].merge(ann, on="source_id", how="left")
q = q[q.mh_gspspec_ann.notna()]; zmc = float(q.mh_gspspec_ann.median()); kmc = float(q.MKs.median())
A = ra.apogee().merge(ann.rename(columns={"mh_gspspec_ann": "ann"}), on="source_id", how="left").dropna(subset=["ann", "col0", "P_puls", "MKs"]).copy()
A["lA"] = np.log10(A.Ap); A["lP"] = np.log10(A.P_puls); A["k"] = A.MKs - kmc; A["z"] = A.ann - zmc; A["d"] = A.FE - A.ann
X = np.column_stack([np.ones(len(A)), A.col0, A.lP, A.k, A.z, A.lA * A.k, A.lA * A.z, A.lA]); Y = A.d.to_numpy(float)
b = np.linalg.lstsq(X, Y, rcond=None)[0]; bs = np.array([np.linalg.lstsq(X[i], Y[i], rcond=None)[0] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))])
se = bs.std(axis=0, ddof=1)
pred = [float(b[-1]), float(se[-1])]; mc = [-0.21369007479998683, 0.05030776653432152]
dd = pred[0] - mc[0]; sd = float(np.hypot(pred[1], mc[1]))
out = {"MC medians": {"M_Ks": kmc, "ANN": zmc}, "MW sample n": int(len(A)), "MW ranges M_Ks/ANN (5,50,95%)": [list(np.percentile(A.MKs, [5, 50, 95])), list(np.percentile(A.ann, [5, 50, 95]))],
       "logA x M_Ks'": [float(b[5]), float(se[5])], "logA x Z'": [float(b[6]), float(se[6])], "predicted effect at MC medians": pred, "MC observed (round 26 raw)": mc,
       "pred - MC": [dd, sd, dd / sd], "verdict": "EXPLAINS" if abs(dd) < 2 * sd else ("DOES NOT" if abs(dd) > 3 * sd else "grey")}
json.dump(out, open("/mnt/project-files/lsp-gc/results/round27_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
