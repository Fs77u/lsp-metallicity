"""POST HOC after round 31: within-GC ANN offset on F1 stars without omega Cen/M54 and with v4-like cuts;
field-minus-GC summary of PREREG31."""
import json, sys
import numpy as np
ns = {}; exec(open("run_round30.py").read().split("full = build(")[0], ns)
b, gc_fe = ns["build"], ns["gc_fe"]; o = {}
f = b(score_min=1, mrp_max=99); f = f[f.F1 == True]
o["F1 no omegaCen/M54"] = gc_fe(f[~f.harris_name.isin(["NGC 5139", "NGC 6715"])], "mh_gspspec_ann", seed=32)
v = b(score_min=3, mrp_max=-2.0); o["F1 v4-like"] = gc_fe(v[v.F1 == True], "mh_gspspec_ann", seed=32)
o["F1 GALAH same stars"] = gc_fe(f, "fe_galah", seed=32); o["F1 APOGEE same stars"] = gc_fe(f, "fe_apo", seed=32)
fl = json.load(open("/mnt/project-files/lsp-gc/results/explore_r30_field_flags.json"))["F1"]
w = np.array([1 / fl[k][1] ** 2 for k in ("APOGEE", "DR19", "GALAH")]); m = float(sum(wi * fl[k][0] for wi, k in zip(w, ("APOGEE", "DR19", "GALAH"))) / w.sum()); s = float(w.sum() ** -0.5)
g = (-0.08933557143505932, 0.02619919292003623); d = m - g[0]; sd = float(np.hypot(s, g[1]))
o["PREREG31 summary field - GC (F1)"] = {"field": [m, s], "GC": list(g), "diff": [d, sd, d / sd], "ci95": [d - 1.96 * sd, d + 1.96 * sd]}
json.dump(o, open("/mnt/project-files/lsp-gc/results/explore_r31_gcF1.json", "w"), indent=1, default=float)
for k, x in o.items(): print(k, x.get("lsp", x), x.get("n"), x.get("n_cl"))
