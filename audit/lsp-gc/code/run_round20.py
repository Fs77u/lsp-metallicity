"""Round 20 (PREREG20.md): amplitude dependence on GSP-Spec ANN, within GC and in the field."""
import json, sys
import numpy as np, pandas as pd
import common as c
from gcfe import gc_fe
from scipy.stats import norm
ann = pd.read_parquet(c.D / "dr4_rvs_ann.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]
G = c.gc(score_min=1, mrp_max=99); G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lA"] = np.log10(G.Ap)
G = G.merge(ann, on="source_id", how="left"); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
out = {"V43a within GC (ANN)": gc_fe(G, "mh_gspspec_ann", coef="lA", names=["b_logA"], seed=20)}
F = c.field(); F = F[(F.Ap > 0) & np.isfinite(F.col0)].copy(); F["lA"] = np.log10(F.Ap); F["lP"] = np.log10(F.P_puls)
F = F.merge(ann, on="source_id", how="left"); rng = np.random.default_rng(2020)
for sv in ("DR19", "GALAH"):
    d = F[F.sv == sv].dropna(subset=["mh_gspspec_ann", "MKs", "col0", "lP", "lA"])
    lab = np.unique(np.digitize(d.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), d.col0, d.lP, d.lA]); Y = d.mh_gspspec_ann.to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]; bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
    out[f"V43b field {sv}"] = {"n": int(len(Y)), "b_logA": [float(b), float(np.std(bs, ddof=1))]}
a = out["V43a within GC (ANN)"]["b_logA"]; D, Gl = out["V43b field DR19"]["b_logA"], out["V43b field GALAH"]["b_logA"]
w = np.array([1 / D[1] ** 2, 1 / Gl[1] ** 2]); fm = float((w[0] * D[0] + w[1] * Gl[0]) / w.sum()); fs = float(w.sum() ** -0.5)
diff = fm - a[0]; sd = float(np.hypot(fs, a[1]))
out["field mean"] = [fm, fs]; out["field - GC"] = [diff, sd]
real = abs(a[0]) < 2 * a[1] and D[0] / D[1] <= -3 and Gl[0] / Gl[1] <= -2 and diff / sd <= -2
out["verdict"] = "REAL (ANN)" if real else ("BIAS-LIKE" if (a[0] / a[1] <= -2 and abs(a[0] - fm) < 2 * sd) else "grey")
thr = float(norm.isf(0.05 / 38 / 2)); out["DISCOVERY"] = bool(real and D[0] / D[1] <= -thr and Gl[0] / Gl[1] <= -2); out["threshold"] = thr
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for k, v in out.items(): print(k, v)
