"""Round 9 (PREREG9.md): field slopes with alternative metallicities for the same stars. Usage: python run_round9.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from stats import labels
import run_round2_apogee as ra
rng = np.random.default_rng(99)
F = c.field(); F = F[(F.Ap > 0) & np.isfinite(F.col0)].copy()
A = ra.apogee(); A["sv"] = "APOGEE"
# deviation (recorded in RESULTS.md): xp.parquet was downloaded for GC/GALAH/DR19 ids only; for APOGEE stars the
# Andrae+2023 value already in the stage4 table (same catalogue) is used.
A_xp = A[["source_id", "mh_xgboost"]].copy()
xp = pd.read_parquet(c.D / "xp.parquet").drop_duplicates("source_id")[["source_id", "mh_xgboost"]]
gs = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]]
# APOGEE xp: stage4 has mh_xgboost already; take the downloaded one for uniformity
out = {}
for sv, dd in [("GALAH", F[F.sv == "GALAH"]), ("DR19", F[F.sv == "DR19"]), ("APOGEE", A)]:
    xpu = A_xp if sv == "APOGEE" else xp
    dd = dd.drop(columns=[k for k in ("mh_xgboost", "mh_gspspec") if k in dd]).merge(xpu, on="source_id", how="left").merge(gs, on="source_id", how="left")
    dd["lA"] = np.log10(dd.Ap); res = {}
    for alt in ("mh_xgboost", "mh_gspspec"):
        d = dd.dropna(subset=["FE", alt, "MKs", "col0", "lA"])
        lab = labels(d, "MKs", "f_ks"); X = np.column_stack([pd.get_dummies(lab).to_numpy(float), d.col0.to_numpy(float)])
        rr = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]  # noqa: E731
        la, f0, f1 = rr(d.lA.to_numpy(float)), rr(d.FE.to_numpy(float)), rr(d[alt].to_numpy(float))
        sl = lambda f, i: np.mean(f[i] * la[i]) / np.var(f[i]) if True else 0  # noqa: E731
        i0 = np.arange(len(la)); s0, s1 = sl(f0, i0), sl(f1, i0)
        bs = np.array([[sl(f0, i), sl(f1, i)] for i in (rng.integers(0, len(la), len(la)) for _ in range(1000))])
        res[alt] = {"n": int(len(d)), "slope_own": float(s0), "se_own": float(bs[:, 0].std(ddof=1)), "slope_alt": float(s1), "se_alt": float(bs[:, 1].std(ddof=1)),
                    "diff_alt_minus_own": float(s1 - s0), "se_diff": float((bs[:, 1] - bs[:, 0]).std(ddof=1)),
                    "r_own_alt": float(np.corrcoef(f0, f1)[0, 1])}
    out[sv] = res
gc_d, gc_s = 0.0638, 0.0832
ver = {}
for alt in ("mh_xgboost", "mh_gspspec"):
    g = out["GALAH"][alt]; att = g["slope_alt"] / g["slope_own"] if g["slope_own"] != 0 else np.nan
    out.setdefault("attenuation_from_GALAH", {})[alt] = float(att)
    for sv in ("DR19", "APOGEE"):
        r = out[sv][alt]; r["slope_alt_corrected"] = float(r["slope_alt"] / att) if 0.2 <= att <= 1.5 else None
cond = []
for sv in ("DR19", "APOGEE"):
    ok = all(out[sv][a]["diff_alt_minus_own"] >= 0.15 and out[sv][a]["diff_alt_minus_own"] / out[sv][a]["se_diff"] >= 2 and
             (abs(out[sv][a]["slope_alt"] - gc_d) < 2 * np.hypot(out[sv][a]["se_alt"], gc_s) or out[sv][a]["slope_alt"] >= -0.15) for a in ("mh_xgboost", "mh_gspspec"))
    bad = all(out[sv][a]["diff_alt_minus_own"] / out[sv][a]["se_diff"] < 1 for a in ("mh_xgboost", "mh_gspspec"))
    cond.append((ok, bad))
out["verdict"] = "SUPPORTED" if all(o for o, _ in cond) else ("REFUTED" if all(b for _, b in cond) else "partly / grey")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
