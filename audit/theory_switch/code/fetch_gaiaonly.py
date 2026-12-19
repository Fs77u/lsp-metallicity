"""PREREG22 sample: Gaia DR4 O-rich LPVs with strict RVS [M/H], plx/err>5, |b|>5; then 2MASS K and AllWISE W4 by id upload.
Usage: python fetch_gaiaonly.py OUT.parquet"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
TAP = "https://gea.esac.esa.int/tap-server/tap"
Q1 = ("SELECT v.source_id, v.score_lpv, v.chemical_type, v.model_phot_frequency, v.model_g_amplitude, v.model_rv_amplitude, "
      "a.mh_gspspec_calib, a.flags_gspspec, a.teff_gspspec_calib, g.parallax, g.parallax_over_error, g.l, g.b "
      "FROM gaiadr4.vari_long_period_variable AS v JOIN gaiadr4.ap_rvs AS a ON a.source_id=v.source_id "
      "JOIN gaiadr4.gaia_source AS g ON g.source_id=v.source_id "
      "WHERE v.score_lpv >= 3 AND v.chemical_type = 'O' AND a.mh_gspspec_calib IS NOT NULL "
      "AND a.flags_gspspec LIKE '0000000000000%' AND g.parallax_over_error > 5 AND ABS(g.b) > 5")
r = requests.post(TAP + "/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", PHASE="RUN", QUERY=Q1), timeout=300, allow_redirects=False)
job = r.headers.get("Location") or r.url
print("job", job, r.status_code, flush=True)
for _ in range(200):
    ph = requests.get(job + "/phase", timeout=60).text.strip()
    if ph in ("COMPLETED", "ERROR", "ABORTED"):
        break
    time.sleep(6)
print("phase", ph, flush=True)
if ph != "COMPLETED":
    print(requests.get(job + "/error", timeout=60).text[:1000]); sys.exit(1)
V = parse_single_table(io.BytesIO(requests.get(job + "/results/result", timeout=600).content)).to_table().to_pandas().rename(columns=str.lower)
for c in V.columns:
    if V[c].dtype == object:
        V[c] = V[c].apply(lambda v: v.decode() if isinstance(v, bytes) else (list(np.ma.filled(np.ma.asarray(v, float), np.nan).ravel()) if np.ndim(v) else v))
print("LPV rows", len(V), flush=True)
V.to_parquet(sys.argv[1].replace(".parquet", "_lpvonly.parquet"))
ids = V.source_id.astype(np.int64).to_numpy(); parts = []
QK = ("SELECT u.sid, t.ks_m, w.w4mpro, w.ph_qual AS w_ph_qual, w.cc_flags FROM tap_upload.ids AS u "
      "LEFT JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tn ON tn.source_id=u.sid LEFT JOIN gaiadr1.tmass_original_valid AS t ON t.designation=tn.original_ext_source_id "
      "LEFT JOIN gaiadr3.allwise_best_neighbour AS wn ON wn.source_id=u.sid LEFT JOIN gaiadr1.allwise_original_valid AS w ON w.allwise_oid=wn.allwise_oid")
for ch in np.array_split(ids, len(ids) // 3000 + 1):
    t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(5):
        try:
            rr = requests.post(TAP + "/sync", timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=QK), files={"ids": ("ids.xml", b.getvalue())})
            rr.raise_for_status(); parts.append(parse_single_table(io.BytesIO(rr.content)).to_table().to_pandas()); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:300], (rr.text[:800] if "rr" in dir() else ""), flush=True); time.sleep(5 * (k + 1))
K = pd.concat(parts).rename(columns=str.lower)
for c in ("w_ph_qual", "cc_flags"):
    K[c] = K[c].apply(lambda v: v.decode() if isinstance(v, bytes) else ("" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v)))
out = V.merge(K.drop_duplicates("sid").rename(columns={"sid": "source_id"}), on="source_id", how="left")
out.to_parquet(sys.argv[1]); print("saved", len(out), "with K", int(out.ks_m.notna().sum()), "with W4", int(out.w4mpro.notna().sum()))
