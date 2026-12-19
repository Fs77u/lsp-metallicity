"""Round 4 (PREREG4.md): within-GC amplitude-dependent metallicity bias, expanded sample. Usage: python run_round4.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from within import within_gc, b_req
from stats import labels
G = c.gc(score_min=2, mrp_max=99)
G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lA"] = np.log10(G.Ap)
xp = pd.read_parquet(c.D / "xp.parquet").drop_duplicates("source_id")
G = G.merge(xp[["source_id", "mh_xgboost"]], on="source_id", how="left")
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet").sort_values("SNR", ascending=False).drop_duplicates("source_id")
G = G.merge(s[["source_id", "FE_H", "FE_H_FLAG"]], on="source_id", how="left")
out = {"n_expanded": int(len(G))}
a = within_gc(G, "mh_xgboost"); out["V18a XP expanded"] = a
out["V18a verdict"] = "SUPPORTED" if a["b_gc"] / a["se"] <= -2 else ("REFUTED" if a["b_gc"] >= 0 else "grey")
out["V18a z"] = a["b_gc"] / a["se"]
b = within_gc(G[G.FE_H_FLAG == 0], "FE_H"); out["V18b APOGEE expanded"] = b
out["V18b verdict"] = "REPLICATES" if (np.sign(b["b_gc"]) == np.sign(a["b_gc"]) and abs(b["b_gc"] / b["se"]) >= 2) else "not replicated"
gc_ = G[G.r_arcmin > G.r_h]; cc = within_gc(gc_, "mh_xgboost"); out["V18c XP outside 1 r_h"] = cc
out["V18c verdict"] = "SUPPORTED-robust" if cc["b_gc"] / cc["se"] <= -2 else "not robust"
# V18d predicted field slope from the V18a bias with true slope 0
F = c.field(); F = F[(F.Ap > 0) & np.isfinite(F.col0)].copy(); F["lA"] = np.log10(F.Ap)
import run_round2_apogee as ra  # noqa: E402
A = ra.apogee(); A["lA"] = np.log10(A.Ap); A["sv"] = "APOGEE"
pred = {}
for sv, dd in [("GALAH", F[F.sv == "GALAH"]), ("DR19", F[F.sv == "DR19"]), ("APOGEE", A)]:
    dd = dd.dropna(subset=["FE", "MKs", "col0", "lA"])
    lab = labels(dd, "MKs", "f_ks"); X = np.column_stack([pd.get_dummies(lab).to_numpy(float), dd.col0.to_numpy(float)])
    rr = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]  # noqa: E731
    fe, la = rr(dd.FE.to_numpy(float)), rr(dd.lA.to_numpy(float))
    obs = np.mean(fe * la) / np.var(fe); p = a["b_gc"] * np.var(la) / np.var(fe)
    pred[sv] = {"observed_slope_K+colour": float(obs), "predicted_from_bias": float(p), "fraction": float(p / obs)}
out["V18d"] = pred
z = out["V18a z"]
out["H18 discovery rule"] = bool(z <= -3.25 and out["V18b verdict"] == "REPLICATES" and out["V18c verdict"] == "SUPPORTED-robust")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
