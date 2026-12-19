"""Round 10 (PREREG10.md). Usage: python run_round10.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from stats import labels
from within import within_gc
sys.path.insert(0, str(c.REPO / "audit"))
from auditlib.sample import base_cuts, STAR_BAD  # noqa: E402
rng = np.random.default_rng(1010); out = {}
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)],
                 columns=["Ap", "Ap_rp", "Ap_bp", "Ap_rv", "P_puls"]); B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
s = s.merge(B, on="source_id", how="left"); s = s[s.score_dr4 >= 3]
s["col0"] = s.phot_bp_mean_mag - s.phot_rp_mean_mag - 1.34 * s.AK_TARG.fillna(0) / 0.36
# V27a
A = base_cuts(s)
g = pd.read_parquet(c.TH / "h03_sample.parquet"); g = g[g.flag_fe_h == 0][["source_id", "fe_h"]]
o = A.merge(g, on="source_id"); o = o[(o.Ap > 0) & np.isfinite(o.col0)].copy(); o["lA"] = np.log10(o.Ap)
X = np.column_stack([np.ones(len(o)), o.MKs, o.col0]); r = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]  # noqa: E731
la, fa, fg = r(o.lA.to_numpy(float)), r(o.FE_H.to_numpy(float)), r(o.fe_h.to_numpy(float))
sl = lambda f, i: np.mean(f[i] * la[i]) / np.var(f[i])  # noqa: E731
i0 = np.arange(len(la)); bs = np.array([[sl(fa, i), sl(fg, i)] for i in (rng.integers(0, len(la), len(la)) for _ in range(2000))])
d = sl(fa, i0) - sl(fg, i0); sd = float((bs[:, 0] - bs[:, 1]).std(ddof=1))
out["V27a GALAH∩APOGEE"] = {"n": int(len(o)), "slope_APOGEE": float(sl(fa, i0)), "slope_GALAH": float(sl(fg, i0)), "diff": float(d), "se_diff": sd, "z": float(d / sd),
                            "verdict": "consistent with H27" if d <= -0.15 else "not consistent"}
# V27b
G = c.gc(score_min=1, mrp_max=99); G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lA"] = np.log10(G.Ap)
st = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet").sort_values("SNR", ascending=False).drop_duplicates("source_id")
G = G.merge(st[["source_id", "FE_H", "FE_H_FLAG"]], on="source_id", how="left").merge(pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]], on="source_id", how="left")
both = G[(G.FE_H_FLAG == 0) & G.mh_gspspec.notna()].copy(); both["dd"] = both.FE_H - both.mh_gspspec
out["V27b GC both systems"] = {"n_both": int(len(both)), "APOGEE": within_gc(both, "FE_H") if len(both) >= 10 else None,
                               "GSP-Spec": within_gc(both, "mh_gspspec") if len(both) >= 10 else None,
                               "difference (APOGEE - GSP)": within_gc(both, "dd") if len(both) >= 10 else None}
dd_ = out["V27b GC both systems"]["difference (APOGEE - GSP)"]
out["V27b verdict"] = ("consistent with H27" if dd_ and dd_["b_gc"] < 0 else "not consistent") if dd_ else "not computed (<10 stars)"
# V27c
q = s[s.mc.astype(bool)].copy(); flag = q.ASPCAPFLAG.fillna(0).astype(np.int64)
q = q[(~q.ell.astype(bool)) & (q.SNR >= 70) & ((flag & STAR_BAD) == 0) & q.TEFF.between(3200, 4500) & (q.LOGG < 2.0) & np.isfinite(q.FE_H) & (q.FE_H_FLAG == 0)
      & ~((q.C_FE - q.O_FE) > 0.2).fillna(False)].copy()
q["smc"] = (q.ra < 40).astype(float); q["MKs"] = q.K - np.where(q.smc == 1, 18.96, 18.48) - q.AK_TARG.fillna(0)
q = q[(q.Ap > 0) & np.isfinite(q.col0) & np.isfinite(q.MKs)].copy(); q["lA"] = np.log10(q.Ap)
lab = np.unique(np.digitize(q.MKs, np.arange(-9.0, -3.0, 0.25)), return_inverse=True)[1]
X = np.column_stack([pd.get_dummies(lab).to_numpy(float), q.smc, q.col0, q.lA]); y = q.FE_H.to_numpy(float)
b = np.linalg.lstsq(X, y, rcond=None)[0][-1]
bb = [np.linalg.lstsq(X[i], y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(y), len(y)) for _ in range(1000))]
se = float(np.std(bb, ddof=1))
xpq = q.mh_xgboost.to_numpy(float); ok = np.isfinite(xpq)
bx = np.linalg.lstsq(X[ok], xpq[ok], rcond=None)[0][-1]
out["V27c Magellanic Clouds APOGEE"] = {"n": int(len(q)), "n_SMC": int(q.smc.sum()), "b_MC": float(b), "se": se, "z": float(b / se),
    "b_MC_XP (descriptive)": float(bx), "n_XP": int(ok.sum()), "FE_H sd": float(q.FE_H.std()),
    "verdict": "as predicted by H27 (but ambiguous with real age-metallicity)" if (b / se <= -3 and b <= -0.2) else "not as predicted"}
out["H27 overall"] = "suggestive at best (pre-declared ceiling)"
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
