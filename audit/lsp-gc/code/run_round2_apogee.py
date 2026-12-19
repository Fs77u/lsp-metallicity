"""APOGEE field sample as in run_round2.py (base_cuts, DR4 score>=3, GALAH duplicates removed, A_puls>0)."""
import sys
import numpy as np, pandas as pd
import common as c
sys.path.insert(0, str(c.REPO / "audit"))
from auditlib.sample import base_cuts  # noqa: E402


def apogee():
    # APOGEE
    s = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet")
    s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
    L = pd.read_parquet(c.D / "apogee_lpv_bands.parquet").drop_duplicates("source_id")
    out = [c.comp(*r) for r in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rp_amplitude, L.model_bp_amplitude, L.model_rv_frequency, L.model_rv_amplitude)]
    B = pd.DataFrame(out, columns=["Ap", "Ap_rp", "Ap_bp", "Ap_rv", "P_puls"]); B["source_id"] = L.source_id.to_numpy(); B["score_dr4"] = L.score_lpv.to_numpy()
    s = s.merge(B, on="source_id", how="left"); s = s[s.score_dr4 >= 3]
    A = base_cuts(s).rename(columns={"FE_H": "FE"})
    gal = pd.read_parquet(c.TH / "h03_sample.parquet").source_id
    n_all = len(A); A = A[~A.source_id.isin(gal)]
    A = A[np.isfinite(A.Ap) & (A.Ap > 0)].copy(); A["grp"] = A.source_id
    A = A.copy(); A["col0"] = A.phot_bp_mean_mag - A.phot_rp_mean_mag - 1.34 * A.AK_TARG.fillna(0) / 0.36  # E(B-V) = A_K / 0.36
    return A
