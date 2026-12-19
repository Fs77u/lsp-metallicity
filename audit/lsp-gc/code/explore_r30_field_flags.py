"""POST HOC (after round 30): field LSP metallicity difference on ANN (round-18 V40c machinery) restricted to
flag-clean ANN stars (F1, F2), to compare with the within-GC offset of flag-clean stars."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")
fl = ann.flags_gspspec_ann.astype(str); ann["F1"] = ~fl.str.contains("[23]"); ann["F2"] = fl.str[:7].str.fullmatch("[09]{7}")
sys.argv = ["x", "/tmp/_r14c.json"]; g = runpy.run_path("run_round14.py"); rng = np.random.default_rng(3131); out = {}
for cut in ["all", "F1", "F2", "not F1"]:
    res = {}
    for nm, D in [("APOGEE", g["A"]), ("DR19", g["N"]), ("GALAH", g["G"])]:
        D = D.drop(columns=[k for k in ("mh_gspspec_ann",) if k in D]).merge(ann[["source_id", "mh_gspspec_ann", "F1", "F2"]], on="source_id", how="left").dropna(subset=["mh_gspspec_ann", "MKs", "y"])
        if cut == "F1": D = D[D.F1 == True]
        if cut == "F2": D = D[D.F2 == True]
        if cut == "not F1": D = D[D.F1 == False]
        lab = np.unique(np.digitize(D.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
        X = np.column_stack([pd.get_dummies(lab).to_numpy(float), D.y.astype(float)]); Y = D.mh_gspspec_ann.to_numpy(float)
        b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]; bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(500))]
        res[nm] = [float(b), float(np.std(bs, ddof=1)), int(len(Y)), int(D.y.sum())]
    out[cut] = res
json.dump(out, open("/mnt/project-files/lsp-gc/results/explore_r30_field_flags.json", "w"), indent=1); print(json.dumps(out, indent=1))
