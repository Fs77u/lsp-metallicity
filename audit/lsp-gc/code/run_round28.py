"""Round 28 (PREREG28.md): is ANN biased for faint giants / in the MC?"""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
import run_round2_apogee as ra
rng = np.random.default_rng(2828)
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]
sys.argv = ["x", "/tmp/_r11h.json"]; q = runpy.run_path("run_round11.py")["q"].merge(ann, on="source_id", how="left"); q = q[q.mh_gspspec_ann.notna()]
out = {"V53a": {}}
for nm, m in [("LMC", q.smc == 0), ("SMC", q.smc == 1)]:
    d = q[m]; out["V53a"][nm] = {"n": int(len(d)), "median FE_H": float(d.FE_H.median()), "median ANN": float(d.mh_gspspec_ann.median()), "median G": float(d.phot_g_mean_mag.median())}
out["V53a"]["LMC-SMC APOGEE"] = out["V53a"]["LMC"]["median FE_H"] - out["V53a"]["SMC"]["median FE_H"]
out["V53a"]["LMC-SMC ANN"] = out["V53a"]["LMC"]["median ANN"] - out["V53a"]["SMC"]["median ANN"]
A = ra.apogee().merge(ann.rename(columns={"mh_gspspec_ann": "ann"}), on="source_id", how="left").dropna(subset=["ann", "col0", "P_puls", "phot_g_mean_mag"]).copy()
A["lA"] = np.log10(A.Ap); A["lP"] = np.log10(A.P_puls); A["g"] = A.phot_g_mean_mag - A.phot_g_mean_mag.median(); A["d"] = A.FE - A.ann
def fit(cols):
    X = np.column_stack([np.ones(len(A))] + [A[k] for k in cols]); Y = A.d.to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0]; bs = np.array([np.linalg.lstsq(X[i], Y[i], rcond=None)[0] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))])
    return {k: [float(b[j + 1]), float(bs[:, j + 1].std(ddof=1))] for j, k in enumerate(cols)}
A["lAxg"] = A.lA * A.g
out["V53b"] = fit(["col0", "lP", "lA", "g"]); out["V53c"] = fit(["col0", "lP", "lA", "g", "lAxg"])
out["MW median G"] = float(A.phot_g_mean_mag.median()); out["MW G 5/95%"] = list(map(float, np.percentile(A.phot_g_mean_mag, [5, 95])))
gb, gi = out["V53b"]["g"], out["V53c"]["lAxg"]
out["verdict"] = "SUPPORTED" if (gb[0] / gb[1] <= -3 and gi[0] / gi[1] >= 2) else ("REFUTED" if (gb[0] >= 0 and gi[0] <= 0) else "mixed")
json.dump(out, open("/mnt/project-files/lsp-gc/results/round28_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
