"""Round 11 (PREREG11.md): MC APOGEE bias with log P control, LMC and SMC. Usage: python run_round11.py OUT.json"""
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
# V27c
q = s[s.mc.astype(bool)].copy(); flag = q.ASPCAPFLAG.fillna(0).astype(np.int64)
q = q[(~q.ell.astype(bool)) & (q.SNR >= 70) & ((flag & STAR_BAD) == 0) & q.TEFF.between(3200, 4500) & (q.LOGG < 2.0) & np.isfinite(q.FE_H) & (q.FE_H_FLAG == 0)
      & ~((q.C_FE - q.O_FE) > 0.2).fillna(False)].copy()
q["smc"] = (q.ra < 40).astype(float); q["MKs"] = q.K - np.where(q.smc == 1, 18.96, 18.48) - q.AK_TARG.fillna(0)
q = q[(q.Ap > 0) & np.isfinite(q.col0) & np.isfinite(q.MKs)].copy(); q["lA"] = np.log10(q.Ap)

q["lP"] = np.log10(q.P_puls); q = q[np.isfinite(q.lP)]
def fit(dd, with_p):
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -3.0, 0.25)), return_inverse=True)[1]
    cols = [pd.get_dummies(lab).to_numpy(float), dd.col0] + ([dd.lP] if with_p else []) + [dd.lA]
    X = np.column_stack(cols); y = dd.FE_H.to_numpy(float)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    bs = np.array([np.linalg.lstsq(X[i], y[i], rcond=None)[0] for i in (rng.integers(0, len(y), len(y)) for _ in range(1000))])
    r = {"n": int(len(y)), "b": float(b[-1]), "se": float(bs[:, -1].std(ddof=1))}
    if with_p: r["coef_logP"] = [float(b[-2]), float(bs[:, -2].std(ddof=1))]
    return r
for gal, m in [("LMC", q.smc == 0), ("SMC", q.smc == 1)]:
    d = q[m]; a0, a1 = fit(d, False), fit(d, True)
    out[gal] = {"without_logP": a0, "with_logP": a1, "shrink": float(1 - a1["b"] / a0["b"]), "z_with": float(a1["b"] / a1["se"])}
L_, S_ = out["LMC"], out["SMC"]
h28 = L_["with_logP"]["b"] <= -0.2 and L_["shrink"] < 0.5 and S_["with_logP"]["b"] < 0
out["H28 verdict"] = "SUPPORTED" if h28 else ("real age effect favoured" if L_["shrink"] >= 0.5 else "grey")
out["discovery"] = bool(L_["z_with"] <= -3.33 and L_["shrink"] < 0.5 and S_["z_with"] <= -2)
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
