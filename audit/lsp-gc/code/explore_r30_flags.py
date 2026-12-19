"""POST HOC exploration after round 30 (not pre-registered): why does the ANN within-GC LSP offset turn negative
for flag-clean stars? Same estimator; compares F1 stars with the rest, and MG/GALAH/APOGEE on F1 stars."""
import json, runpy, sys
import numpy as np, pandas as pd
sys.argv = ["x"]
ns = {}
src = open("run_round30.py").read().split("full = build(")[0]; exec(src, ns)
full = ns["build"](score_min=1, mrp_max=99); gc_fe = ns["gc_fe"]
o = {}
F1 = full[full.F1 == True]; R = full[(full.F1 == False) & full.mh_gspspec_ann.notna()]
o["ANN F1"] = gc_fe(F1, "mh_gspspec_ann", seed=31); o["ANN not F1"] = gc_fe(R, "mh_gspspec_ann", seed=31)
o["MG on F1 stars"] = gc_fe(F1, "mh_gspspec", seed=31)
o["ANN on F1, +teff_ann"] = gc_fe(F1, "mh_gspspec_ann", covs=("teff_gspspec_ann",), names=(None, "lsp"), seed=31)
full["notF1"] = ((full.F1 == False) & full.mh_gspspec_ann.notna()).astype(float)
full["lsp_x_notF1"] = full.lsp * full.notF1
o["ANN interaction (lsp x notF1)"] = gc_fe(full, "mh_gspspec_ann", covs=("notF1", "lsp"), names=(None, "lsp", None), coef="lsp_x_notF1", seed=31)
d = full[full.mh_gspspec_ann.notna()]
o["LSP share F1 vs not"] = [float(F1.lsp.mean()), float(R.lsp.mean())]
o["median teff_ann F1 vs not"] = [float(F1.teff_gspspec_ann.median()), float(R.teff_gspspec_ann.median())]
o["median MKs F1 vs not"] = [float(F1.MKs.median()), float(R.MKs.median())]
o["which digits fail (share of not-F1 with 2/3 at position)"] = {i: float(R.merge(ns["ann"][["source_id", "fl"]], on="source_id").fl.str[i].isin(["2", "3"]).mean()) for i in range(12)}
json.dump(o, open("/mnt/project-files/lsp-gc/results/explore_r30_flags.json", "w"), indent=1, default=float); print(json.dumps(o, indent=1, default=float))
