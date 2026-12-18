"""Audit step 3: per-star table APOGEE DR17 x Gaia DR4 (independent build).

Usage:
  python a03_build.py APOGEE_SLIM.parquet GAIA_DIR OUT.parquet           # fresh Gaia rows from a02
  python a03_build.py APOGEE_SLIM.parquet --project PROJECT.parquet OUT.parquet
      fallback when the Gaia archive is unreachable: Gaia-side columns (classification included) are
      taken from the project's table and only the APOGEE side is rebuilt here.
Duplicates: APOGEE stars observed more than once (several APOGEE_IDs / telescopes for one Gaia source)
are reduced to the entry with the highest SNR, after removing EXTRATARG bit 4 (duplicate) entries.
"""
import glob, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402

a = pd.read_parquet(sys.argv[1])
a = a[(a.GAIAEDR3_SOURCE_ID > 0)]
n_all = len(a)
a = a[(a.EXTRATARG.fillna(0).astype(int) & 16) == 0]
a = a.sort_values("SNR", ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
print(f"APOGEE with EDR3 id: {n_all}; after EXTRATARG&16 and per-source dedup: {len(a)}")

if sys.argv[2] == "--project":
    g = pd.read_parquet(sys.argv[3])
    keep = ["source_id", "lsp_dom", "lsp_any", "ell", "p_dom", "a_dom", "amp_lsp", "ra", "dec", "l", "b", "parallax",
            "parallax_over_error", "ruwe", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "phot_g_n_obs",
            "mh_xgboost", "mc", "GAIAEDR3_SOURCE_ID"]
    g = g[keep].rename(columns={"GAIAEDR3_SOURCE_ID": "edr3_id"})
    g["is_lpv"] = True
    g["order_ok"] = np.nan
    outp = sys.argv[4]
else:
    g = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(Path(sys.argv[2]) / "g*.parquet")))])
    g = g.rename(columns={"SOURCE_ID": "source_id"})  # TAP returns upper case for this alias
    print("Gaia rows:", len(g), "unique EDR3:", g.edr3_id.nunique(), "unique DR4:", g.source_id.nunique())
    # one DR4 source per EDR3 id: probable_match first, then closest, then smallest |dG|
    pm = g.probable_match.fillna(False).astype(bool) if "probable_match" in g else True
    g = g.assign(_d=g.angular_distance.fillna(99) + 0.01 * g.magnitude_difference.abs().fillna(9) + 1000 * (~pm))
    g = g.sort_values("_d").drop_duplicates("edr3_id").drop_duplicates("source_id").drop(columns="_d")
    g["is_lpv"] = g.score_lpv.notna()
    res = []
    for f, amp, arv in zip(g.model_phot_frequency, g.model_g_amplitude, g.model_rv_amplitude):
        if f is None or amp is None or (np.isscalar(f) and not np.isfinite(f)):
            res.append((False, False, np.nan, np.nan, np.nan, np.nan, False)); continue
        P, A, ok = split_fourier(f, amp)
        dom, anyp, i = classify(P, A)
        lspA = A[(A < 0.35) & (A < 1e-7 * P ** 2.5)]
        rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
        res.append((dom, anyp, P[i] if i >= 0 else np.nan, A[i] if i >= 0 else np.nan,
                    lspA.max() if len(lspA) else np.nan, rv1, ok))
    r = pd.DataFrame(res, columns=["lsp_dom", "lsp_any", "p_dom", "a_dom", "amp_lsp", "a_rv1", "order_ok"], index=g.index)
    g = pd.concat([g, r], axis=1)
    g["ell"] = eq9(g.a_dom, g.a_rv1)
    g["parallax_over_error"] = g.parallax / g.parallax_error
    ra, dec = np.radians(g.ra), np.radians(g.dec)
    def sep(ra0, de0):
        ra0, de0 = np.radians(ra0), np.radians(de0)
        c = np.sin(dec) * np.sin(de0) + np.cos(dec) * np.cos(de0) * np.cos(ra - ra0)
        return np.degrees(np.arccos(np.clip(c, -1, 1)))
    g["mc"] = (sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)
    outp = sys.argv[3]
s = g.merge(a, left_on="edr3_id", right_on="GAIAEDR3_SOURCE_ID", how="inner")
s.to_parquet(outp)
print(len(s), "rows;", int(s.is_lpv.sum()), "DR4 LPVs (score_lpv present);",
      int((s.is_lpv & (s.get("score_lpv", pd.Series(3, index=s.index)) >= 3)).sum()), "with score>=3")
