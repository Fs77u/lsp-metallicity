"""Round 26 (PREREG26.md): amplitude correction for ASPCAP [Fe/H], calibrated on APOGEE field, validated on unused + MC."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
sys.path.insert(0, str(c.REPO / "audit")); sys.path.insert(0, str(c.REPO / "audit" / "referee5"))
from auditlib.sample import base_cuts  # noqa: E402
from t_common import beta  # noqa: E402
import run_round25 as r25  # noqa: E402  (defines AL, ann; runs round 25 quickly)
rng = np.random.default_rng(2626)
AL, ann = r25.AL, r25.ann
s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
B = pd.DataFrame([c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)], columns=["Ap", "a", "b", "cc", "P_puls"])
B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
s = s.merge(B, on="source_id", how="left").merge(AL, on="source_id", how="left").merge(ann, on="source_id", how="left")
s["col0"] = s.phot_bp_mean_mag - s.phot_rp_mean_mag - 1.34 * s.AK_TARG.fillna(0) / 0.36
def terms(d):
    return np.column_stack([np.log10(d.Ap.clip(0.003)), (d.Ap == 0).astype(float), np.log10(d.Al.fillna(0).clip(0.003)), (~(d.Al > 0)).astype(float)])
gal = pd.read_parquet(c.TH / "h03_sample.parquet").source_id
cal = base_cuts(s[s.score_dr4 >= 3]); cal = cal[~cal.source_id.isin(gal) & np.isfinite(cal.Ap) & cal.mh_gspspec_ann.notna() & np.isfinite(cal.col0)].copy()
X = np.column_stack([np.ones(len(cal)), terms(cal), cal.col0]); y = (cal.FE_H - cal.mh_gspspec_ann).to_numpy(float)
coef = np.linalg.lstsq(X, y, rcond=None)[0]; amp = coef[1:5]
def corr(d): return d.FE_H - terms(d) @ amp
used = set(base_cuts(s[s.score_dr4 >= 3]).source_id)
v1 = s[~s.source_id.isin(used) & ~s.mc.astype(bool) & (s.score_dr4 >= 3) & (s.Ap > 0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0) & s.mh_gspspec_ann.notna()]
v1 = v1[~v1.ell.astype(bool) & ~((v1.C_FE - v1.O_FE) > 0.2).fillna(False)].copy()
sys.argv = ["x", "/tmp/_r11f.json"]; q = runpy.run_path("run_round11.py")["q"].merge(AL, on="source_id", how="left").merge(ann, on="source_id", how="left")
q = q[q.mh_gspspec_ann.notna()].copy()
def val(d, gal_dummy):
    d = d.dropna(subset=["col0", "P_puls"]).copy(); d["yc"] = corr(d) - d.mh_gspspec_ann; d["yr"] = d.FE_H - d.mh_gspspec_ann
    Xv = np.column_stack([np.ones(len(d)), d.col0, np.log10(d.P_puls)] + ([d.smc] if gal_dummy else []) + [np.log10(d.Ap)])
    r = {}
    for k in ("yr", "yc"):
        Y = d[k].to_numpy(float); b = np.linalg.lstsq(Xv, Y, rcond=None)[0][-1]
        bs = [np.linalg.lstsq(Xv[i], Y[i], rcond=None)[0][-1] for i in (rng.integers(0, len(Y), len(Y)) for _ in range(1000))]
        r["raw" if k == "yr" else "corrected"] = [float(b), float(np.std(bs, ddof=1))]
    r["n"] = int(len(d)); return r
out = {"calibration": {"n": int(len(cal)), "a": float(coef[0]), "b1_logApuls": float(amp[0]), "b2_Apuls0": float(amp[1]), "b3_logALSP": float(amp[2]), "b4_noLSP": float(amp[3]), "c_col0": float(coef[5]),
                       "formula": "FE_corr = FE_ASPCAP - (b1*log10(max(A_puls,0.003)) + b2*[A_puls=0] + b3*log10(max(A_LSP,0.003)) + b4*[no LSP])"},
       "validation never-used APOGEE": val(v1, False), "validation MC": val(q, True)}
ok = all(abs(out[k]["corrected"][0]) < 0.1 and abs(out[k]["corrected"][0]) < 2 * out[k]["corrected"][1] for k in ("validation never-used APOGEE", "validation MC"))
bad = any(out[k]["corrected"][0] <= -0.2 and out[k]["corrected"][0] / out[k]["corrected"][1] <= -3 for k in ("validation never-used APOGEE", "validation MC"))
out["verdict"] = "WORKS" if ok else ("FAILS" if bad else "partial")
A = cal.rename(columns={"FE_H": "FE_raw"}).assign(FE=lambda d: d.FE_raw)
out["beta APOGEE raw (calibration stars)"] = beta(A); out["beta APOGEE corrected"] = beta(A.assign(FE=corr(cal.rename(columns={}))))
json.dump(out, open("/mnt/project-files/lsp-gc/results/round26_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
