"""Round 8 (PREREG8.md): within-GC bias with Gaia DR4 GSP-Spec, epoch scatter, GSP-Phot, meta. Usage: python run_round8.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from within import within_gc
G = c.gc(score_min=1, mrp_max=99); G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lA"] = np.log10(G.Ap)
r = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id"); x = pd.read_parquet(c.D / "dr4_xp.parquet").drop_duplicates("source_id")
G = G.merge(r, on="source_id", how="left").merge(x[["source_id", "mh_gspphot"]], on="source_id", how="left")
fl = G.flags_gspspec.fillna("").astype(str)
G["goodflag"] = [(len(s) >= 13 and all(ch in "01" for ch in s[:13])) for s in fl]
out = {}
a = within_gc(G, "mh_gspspec"); out["V25a GSP-Spec"] = a
out["V25a verdict"] = "REPLICATES" if a["b_gc"] / a["se"] <= -2 else ("CONTRADICTS" if a["b_gc"] / a["se"] >= 2 else "neither")
b = within_gc(G[G.goodflag], "mh_gspspec"); out["V25b GSP-Spec good flags"] = b
out["V25b verdict"] = "REPLICATES" if b["b_gc"] / b["se"] <= -2 else ("CONTRADICTS" if b["b_gc"] / b["se"] >= 2 else "neither")
Ge = G[(G.mh_gspspec_epoch_ntransits >= 2) & (G.mh_gspspec_epoch_std > 0)].copy(); Ge["lstd"] = np.log10(Ge.mh_gspspec_epoch_std)
if len(Ge) >= 30:
    e = within_gc(Ge, "lstd"); out["V25c log epoch std of [M/H]"] = e
    out["V25c verdict"] = "SUPPORTED" if e["b_gc"] / e["se"] >= 2 else ("REFUTED" if e["b_gc"] <= 0 else "grey")
else:
    out["V25c verdict"] = f"not computed: epoch std of [M/H] is published for {len(Ge)} GC sample stars (1 star in the whole download)"
out["V25d DR4 GSP-Phot (not independent of XP)"] = within_gc(G, "mh_gspphot")
r5 = json.load(open("/mnt/project-files/lsp-gc/results/round5_results.json")); r4 = json.load(open("/mnt/project-files/lsp-gc/results/round4_results.json"))
sy = {"XP": r5["V20c XP within GC score>=1"], "APOGEE": r4["V18b APOGEE expanded"], "GALAH": r5["V20b GALAH within GC"], "GSP-Spec": a}
w = np.array([1 / s["se"] ** 2 for s in sy.values()]); bb = np.array([s["b_gc"] for s in sy.values()]); m = float((w * bb).sum() / w.sum()); sm = float(w.sum() ** -0.5)
out["V25e meta"] = {"b": m, "se": sm, "z": m / sm, "chi2": float((w * (bb - m) ** 2).sum()), "k": 4, "systems": {k: [v["b_gc"], v["se"]] for k, v in sy.items()}}
out["H18 verdict"] = ("DISCOVERY" if (m / sm <= -3.30 and out["V25a verdict"] == "REPLICATES") else "suggestive" if m / sm <= -2 else "not supported")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
