"""Build the four samples WITHOUT the M_Ks cut, keeping the paper's (baseline) A_Ks as AK0.
Usage: python d00_samples.py OUTDIR APOGEE_STAGE4 STAGE3_STARS KINEMATICS [GALAH GALAH_LPV] [DR19_SAMPLE_PRECUT]
Selections are copied from auditlib.sample.base_cuts (APOGEE), audit/followup3/h03 (GALAH),
audit/scripts/a06 (XP wide). Each output: source_id, ra, dec, parallax, K, AK0, FE, y [, G, lnobs]."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
cols = ["source_id", "ra", "dec", "parallax", "K", "AK0", "FE", "y"]

# APOGEE DR17 (paper sample = base_cuts with AK_TARG; stars with NaN AK_TARG are dropped there)
s = pd.read_parquet(sys.argv[2])
A = base_cuts(s, mks_max=99, ak_missing="zero")
A["AK0"] = A.AK_TARG.clip(lower=0)            # NaN kept -> excluded in the baseline, as in the paper
A["FE"] = A.FE_H
A[cols + ["mh_xgboost"]].to_parquet(out / "apogee.parquet"); print("APOGEE pre-cut", len(A))

# XP wide sample (a06_xp_spatial.py)
t = pd.read_parquet(sys.argv[3]); k = pd.read_parquet(sys.argv[4])
t = t.merge(k[["source_id", "radial_velocity"]], on="source_id", how="left")
X = t[~t.ell.astype(bool) & ~t.bulge.astype(bool) & (t.parallax_over_error > 5) & np.isfinite(t.radial_velocity)].copy()
X["FE"] = X.mh_xgboost.astype(float); X["K"] = X.k_m_2mass; X["AK0"] = 0.078 * X.A0_map.fillna(0)
X["G"] = X.phot_g_mean_mag - 10; X["lnobs"] = np.log10(X.phot_g_n_obs) - 2.8
X["y"] = X.lsp_dom.astype(float)
X = X[np.isfinite(X[["FE", "K", "G", "lnobs"]]).all(axis=1)]
X[cols + ["G", "lnobs"]].to_parquet(out / "xp.parquet"); print("XP pre-cut", len(X))

# GALAH DR4 (h03_galah_beta.py)
if len(sys.argv) > 6:
    g = pd.read_parquet(sys.argv[5]); L = pd.read_parquet(sys.argv[6])
    q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
    g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)]
    g = g.sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
    L = L[L.score_lpv >= 3].copy()
    cls = []
    for f, amp, arv in zip(L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
        P, Am, _ = split_fourier(f, amp); dom, anyp, i = classify(P, Am)
        rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
        cls.append((dom, Am[i] if i >= 0 else np.nan, rv1))
    L[["lsp_dom", "a_dom", "a_rv1"]] = pd.DataFrame(cls, index=L.index)
    L["ell"] = eq9(L.a_dom, L.a_rv1)
    d = g.merge(L, left_on="gaiadr3_source_id", right_on="source_id", how="inner")
    ra, dec = np.radians(d.ra), np.radians(d.dec)
    def sep(r0, d0):
        r0, d0 = np.radians(r0), np.radians(d0)
        return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
    d["mc"] = (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
    d = d[~d.mc & ~d.ell.astype(bool) & (d.parallax / d.parallax_error > 5)].copy()
    d["K"] = d.ks_m; d["AK0"] = d.a_ks.fillna(0).clip(lower=0); d["FE"] = d.fe_h.astype(float); d["y"] = d.lsp_dom.astype(float)
    d[cols].to_parquet(out / "galah.parquet"); print("GALAH pre-cut", len(d))

# SDSS-V DR19 new stars without quality flags: pre-cut table supplied (source_id, ra, dec, parallax, K, AK0, FE, y)
if len(sys.argv) > 7:
    n = pd.read_parquet(sys.argv[7]); n[cols].to_parquet(out / "dr19.parquet"); print("DR19 pre-cut", len(n))
