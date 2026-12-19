"""Round 19 (PREREG19.md): within-GC LSP offset with GALAH DR4 and APOGEE DR17 (expanded), meta with GSP-Spec ANN."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import norm
import common as c
from gcfe import gc_fe
G = c.gc(score_min=1, mrp_max=99); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
gl = pd.read_parquet(c.D / "galah_gc_oc.parquet"); gl = gl[gl.flag_fe_h == 0].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
G = G.merge(gl[["gaiadr3_source_id", "fe_h"]].rename(columns={"gaiadr3_source_id": "source_id", "fe_h": "fe_galah"}), on="source_id", how="left")
st = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet").sort_values("SNR", ascending=False).drop_duplicates("source_id")
G = G.merge(st[["source_id", "FE_H", "FE_H_FLAG"]], on="source_id", how="left"); G["fe_apo"] = np.where(G.FE_H_FLAG == 0, G.FE_H, np.nan)
out = {"V41a GALAH": gc_fe(G, "fe_galah", seed=19), "V41b APOGEE": gc_fe(G, "fe_apo", seed=19)}
r18 = json.load(open("/mnt/project-files/lsp-gc/results/round18_results.json"))
sy = {"GALAH": out["V41a GALAH"]["lsp"], "APOGEE": out["V41b APOGEE"]["lsp"], "GSP-Spec ANN": r18["V40a ANN"]["lsp"]}
w = np.array([1 / v[1] ** 2 for v in sy.values()]); m = float(sum(wi * v[0] for wi, v in zip(w, sy.values())) / w.sum()); s = float(w.sum() ** -0.5)
out["V41c meta"] = {"b": m, "se": s, "ci95": [m - 1.96 * s, m + 1.96 * s], "chi2": float(sum(wi * (v[0] - m) ** 2 for wi, v in zip(w, sy.values()))), "systems": sy}
out["H41 verdict"] = ("NO OFFSET" if (abs(m) < 2 * s and m - 1.96 * s > -0.078) else "OFFSET" if (m <= -0.04 and m / s <= -2) else "not excluded")
f = r18["V40c field DeltaZ ANN"]; zD, zG = f["DR19"][0] / f["DR19"][1], f["GALAH"][0] / f["GALAH"][1]
out["H42"] = {"DR19 z": zD, "GALAH z": zG, "threshold": float(norm.isf(0.05 / 37 / 2)),
              "DISCOVERY (post hoc for the field part)": bool(out["H41 verdict"] == "NO OFFSET" and zD <= -norm.isf(0.05 / 37 / 2) and zG <= -2)}
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for k, v in out.items(): print(k, v)
