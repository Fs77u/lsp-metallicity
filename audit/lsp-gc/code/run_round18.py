"""Round 18 (PREREG18.md): within-GC LSP offset with GSP-Spec ANN; field DeltaZ with ANN."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
from gcfe import gc_fe
G = c.gc(score_min=1, mrp_max=99); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].copy()
ann = pd.read_parquet(c.D / "dr4_rvs_ann.parquet").drop_duplicates("source_id"); mg = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]]
G = G.merge(ann, on="source_id", how="left").merge(mg, on="source_id", how="left"); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
out = {}
out["V40a ANN"] = gc_fe(G, "mh_gspspec_ann", seed=18)
B = G.dropna(subset=["mh_gspspec_ann", "mh_gspspec"]).copy(); B["d"] = B.mh_gspspec_ann - B.mh_gspspec
out["V40b ANN same stars"] = gc_fe(B, "mh_gspspec_ann", seed=18); out["V40b MG same stars"] = gc_fe(B, "mh_gspspec", seed=18)
out["V40b ANN - MG"] = gc_fe(B, "d", seed=18)
a, dd = out["V40a ANN"]["lsp"], out["V40b ANN - MG"]["lsp"]
out["verdict"] = ("SPECTRA" if (a[0] / a[1] <= -2 and abs(dd[0]) < 2 * dd[1]) else "PIPELINE" if (abs(a[0]) < 2 * a[1] and dd[0] / dd[1] >= 2) else "undetermined")
# V40c field DeltaZ with ANN (round-14 machinery)
sys.argv = ["x", "/tmp/_r14.json"]; g = runpy.run_path("run_round14.py")
rng = np.random.default_rng(1818); res = {}
for nm, D in [("APOGEE", g["A"]), ("DR19", g["N"]), ("GALAH", g["G"])]:
    D = D.drop(columns=[k for k in ("mh_gspspec_ann",) if k in D]).merge(ann[["source_id", "mh_gspspec_ann"]], on="source_id", how="left").dropna(subset=["mh_gspspec_ann", "MKs", "y"])
    lab = np.unique(np.digitize(D.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), D.y.astype(float)]); Y = D.mh_gspspec_ann.to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]; bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
    res[nm] = [float(b), float(np.std(bs, ddof=1)), int(len(Y))]
w = np.array([1 / v[1] ** 2 for v in res.values()]); m = float(sum(wi * v[0] for wi, v in zip(w, res.values())) / w.sum())
res["combined"] = [m, float(w.sum() ** -0.5)]; out["V40c field DeltaZ ANN"] = res
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 and sys.argv[1].endswith("round18_results.json") else "/mnt/project-files/lsp-gc/results/round18_results.json", "w"), indent=1, default=float)
for k, v in out.items(): print(k, v)
