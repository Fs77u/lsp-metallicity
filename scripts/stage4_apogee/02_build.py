"""Stage 4 (APOGEE), step 2: per-star table = Gaia DR4 LPV (score>=3) x APOGEE DR17 allStarLite.

Inputs (not in git, large): /home/user/work/allstar_slim.parquet (allStarLite columns + astroNN dist/age),
/home/user/work/rows/*.parquet (DR4 LPV rows for APOGEE-matched source_ids, 01b).
Output: data/stage4_apogee_stars.parquet
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import lsp_flags, is_ellipsoidal, is_lsp_period  # noqa
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa

W = Path("/home/user/work")


def sep_deg(ra, dec, ra0, dec0):
    r = np.radians
    c = np.sin(r(dec)) * np.sin(r(dec0)) + np.cos(r(dec)) * np.cos(r(dec0)) * np.cos(r(ra - ra0))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


g = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(W / "rows/*.parquet")))])
g.columns = [c.lower() for c in g.columns]
g = g.loc[:, ~g.columns.duplicated()].drop_duplicates("source_id")
P, A = g_periods_amplitudes(g)
dom = np.nanargmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
rows = np.arange(len(A))
o = pd.DataFrame({"source_id": g.source_id.to_numpy()})
o["lsp_dom"], o["lsp_any"] = lsp_flags(P, A)
o["ell"] = is_ellipsoidal(A[rows, dom], rv_amplitude(g))
o["p_dom"], o["a_dom"] = P[rows, dom], A[rows, dom]
lspA = np.where(is_lsp_period(P, A), A, np.nan)
o["amp_lsp"] = np.where(np.isfinite(lspA).any(1), np.nanmax(np.where(np.isfinite(lspA), lspA, -1), 1), np.nan)
for c in ["ra", "dec", "l", "b", "parallax", "parallax_over_error", "ruwe", "phot_g_mean_mag",
          "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_g_n_obs", "mh_xgboost"]:
    o[c] = g[c].to_numpy()
o["mc"] = (sep_deg(o.ra, o.dec, 80.89, -69.76) < 12) | (sep_deg(o.ra, o.dec, 13.19, -72.83) < 7)

a = pd.read_parquet(W / "allstar_slim.parquet")
a = a[(a.GAIAEDR3_SOURCE_ID > 0) & ((a.EXTRATARG & 16) == 0)]
# one APOGEE entry per star: highest SNR
a = a.sort_values("SNR", ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
s = o.merge(a, left_on="source_id", right_on="GAIAEDR3_SOURCE_ID", how="inner")
with np.errstate(invalid="ignore", divide="ignore"):
    s["MKs_plx"] = s.K - s.AK_TARG.clip(lower=0) + 5 * np.log10(s.parallax / 1000) + 5
    s["MKs_nn"] = s.K - s.AK_TARG.clip(lower=0) - 5 * np.log10(s.nn_dist) + 5
for c in ["FE_H", "M_H", "O_FE", "MG_FE", "SI_FE", "C_FE", "ALPHA_M", "TEFF", "LOGG", "AK_TARG"]:
    s.loc[s[c] < -9000, c] = np.nan
s["JK"] = s.J - s.K
s.to_parquet(ROOT / "data" / "stage4_apogee_stars.parquet")
print(len(o), "LPV rows;", len(s), "matched to APOGEE")
