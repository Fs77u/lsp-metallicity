"""Round 22 (PREREG22.md): blind replication in never-used APOGEE LPVs."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import norm
import common as c
sys.path.insert(0, str(c.REPO / "audit"))
from auditlib.sample import base_cuts  # noqa: E402
rng = np.random.default_rng(2222)
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)], columns=["Ap", "a", "b", "cc", "P_puls"])
B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy(); s = s.merge(B, on="source_id", how="left")
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")[["source_id", "mh_gspspec_ann"]]
used = set(base_cuts(s[s.score_dr4 >= 3]).source_id)
r = s[~s.source_id.isin(used) & ~s.mc.astype(bool) & (s.score_dr4 >= 3) & (s.Ap > 0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)].merge(ann, on="source_id")
r = r[r.mh_gspspec_ann.notna()]; n_all = len(r)
r = r[~r.ell.astype(bool) & ~((r.C_FE - r.O_FE) > 0.2).fillna(False)].copy()
r["col0"] = r.phot_bp_mean_mag - r.phot_rp_mean_mag - 1.34 * r.AK_TARG.fillna(0) / 0.36
r["lP"] = np.log10(r.P_puls); r["lA"] = np.log10(r.Ap); r["d"] = r.FE_H - r.mh_gspspec_ann
r = r.dropna(subset=["col0", "lP", "lA", "d"])


def ols(cols, y):
    X = np.column_stack([np.ones(len(r))] + [r[k] for k in cols] + [r.lA]); Y = r[y].to_numpy(float)
    b = np.linalg.lstsq(X, Y, rcond=None)[0][-1]
    bs = [np.linalg.lstsq(X[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
    se = float(np.std(bs, ddof=1)); return {"b": float(b), "se": se, "z": float(b / se)}


out = {"n_never_used": int(n_all), "n_after_ell_carbon": int(len(r)), "primary APOGEE-ANN": ols(["col0", "lP"], "d"),
       "secondary + TEFF": ols(["col0", "lP", "TEFF"], "d"), "descriptive ANN alone": ols(["col0", "lP"], "mh_gspspec_ann"),
       "descriptive APOGEE alone": ols(["col0", "lP"], "FE_H")}
thr = float(norm.isf(0.05 / 42 / 2)); p = out["primary APOGEE-ANN"]
out["threshold"] = thr; out["verdict"] = "DISCOVERY (blind replication)" if p["z"] <= -thr else ("REFUTED" if p["b"] >= 0 else "not significant")
json.dump(out, open("/mnt/project-files/lsp-gc/results/round22_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1))
