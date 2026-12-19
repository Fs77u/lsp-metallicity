"""Round 5 (PREREG5.md). Usage: python run_round5.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from within import within_gc
rng = np.random.default_rng(55)
out = {}
# V20a open clusters
o = pd.read_csv(c.REPO / "results/stage5_oc/members.csv")
L = pd.read_parquet(c.D / "oc_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude,
                  L.model_rv_frequency, L.model_rv_amplitude)], columns=["Ap", "Ap_rp", "Ap_bp", "Ap_rv", "P_puls"]); B["source_id"] = L.source_id.to_numpy()
o = o.merge(B, on="source_id", how="left"); o["delta"] = o.mh_own - o.mh_cl
oo = o[(o.Ap > 0) & np.isfinite(o.delta) & np.isfinite(o.M_RP)].copy()
X = np.column_stack([np.ones(len(oo)), np.log10(oo.Ap), oo.M_RP]); y = oo.delta.to_numpy()
b = np.linalg.lstsq(X, y, rcond=None)[0][1]
bs = [np.linalg.lstsq(X[i], y[i], rcond=None)[0][1] for i in (rng.integers(0, len(y), len(y)) for _ in range(2000))]
se = float(np.std(bs, ddof=1)); out["V20a open clusters"] = {"n": int(len(oo)), "n_clusters": int(oo.name.nunique()), "b": float(b), "se": se, "z": float(b / se),
    "n_with_Ap_any": int(np.isfinite(o.Ap).sum())}
out["V20a verdict"] = "REPLICATES" if b / se <= -2 else ("same sign, weak" if b / se <= -1 else "not replicated")
# GC
G = c.gc(score_min=1, mrp_max=99); G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lA"] = np.log10(G.Ap)
xp = pd.read_parquet(c.D / "xp.parquet").drop_duplicates("source_id"); G = G.merge(xp[["source_id", "mh_xgboost"]], on="source_id", how="left")
gl = pd.read_parquet(c.D / "galah_gc_oc.parquet"); gl = gl[gl.flag_fe_h == 0].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
G = G.merge(gl[["gaiadr3_source_id", "fe_h"]].rename(columns={"gaiadr3_source_id": "source_id", "fe_h": "fe_galah"}), on="source_id", how="left")
out["V20b GALAH within GC"] = within_gc(G, "fe_galah")
out["V20c XP within GC score>=1"] = within_gc(G, "mh_xgboost")
v = out["V20c XP within GC score>=1"]; out["V20c verdict"] = "SUPPORTED" if v["b_gc"] / v["se"] <= -2 else "not supported"
r4 = json.load(open("/mnt/project-files/lsp-gc/results/round4_results.json"))
sys_ = [out["V20c XP within GC score>=1"], r4["V18b APOGEE expanded"], out["V20b GALAH within GC"]]
w = np.array([1 / s["se"] ** 2 for s in sys_]); bb = np.array([s["b_gc"] for s in sys_])
m = float((w * bb).sum() / w.sum()); sm = float(w.sum() ** -0.5)
out["V20d meta (XP, APOGEE, GALAH)"] = {"b": m, "se": sm, "z": m / sm, "chi2": float((w * (bb - m) ** 2).sum())}
z = m / sm
out["H18 verdict"] = ("DISCOVERY" if (z <= -3.26 and out["V20a verdict"] == "REPLICATES") else "suggestive" if z <= -2 else "not supported")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
