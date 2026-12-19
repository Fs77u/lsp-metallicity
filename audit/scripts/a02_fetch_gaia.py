"""Audit step 2: Gaia DR4 rows for APOGEE giants, fetched independently of the project.

Differences from the project (scripts/stage4_apogee/01_fetch_lpv_upload.py):
 * EDR3 -> DR4 identifiers through gaiadr4.dr3_neighbourhood (the project joins EDR3 ids directly to
   DR4 source_id, silently losing any source whose identifier changed);
 * gaia_source rows are kept for ALL uploaded giants (LEFT JOIN to the LPV table), so that
   non-LPV giants are available for the collider-bias test;
 * raw Fourier arrays are stored; classification is done by audit/auditlib/lspclass.py.
Usage: python a02_fetch_gaia.py APOGEE_SLIM.parquet OUT_DIR
"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
a = pd.read_parquet(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
with np.errstate(invalid="ignore", divide="ignore"):
    mk = a.K + 5 * np.log10(a.GAIAEDR3_PARALLAX / 100)
pre = (a.GAIAEDR3_SOURCE_ID > 0) & (((a.GAIAEDR3_PARALLAX > 0) & (mk < -3.5) & ~(a.LOGG > 2.5))
       | ((a.MEMBERFLAG > 0) & ~(a.LOGG > 2.5)))  # + cluster members (follow-up test 1)
ids = np.unique(a.GAIAEDR3_SOURCE_ID[pre].to_numpy())
print(len(ids), "EDR3 ids of APOGEE bright giants (M_K<-3.5 with EDR3 parallax)", flush=True)
Q = """SELECT u.sid AS edr3_id, n.source_id AS source_id, n.angular_distance, n.magnitude_difference, n.probable_match,
 gs.ra, gs.dec, gs.l, gs.b, gs.parallax, gs.parallax_error, gs.ruwe, gs.phot_g_mean_mag, gs.phot_bp_mean_mag,
 gs.phot_rp_mean_mag, gs.phot_g_n_obs, gs.phot_variable_flag,
 lpv.score_lpv, lpv.model_phot_frequency, lpv.model_g_amplitude, lpv.model_rv_amplitude, lpv.model_rv_frequency,
 lpv.model_phot_num_frequencies, lpv.chemical_type, x.mh_xgboost
FROM tap_upload.ids AS u
JOIN gaiadr4.dr3_neighbourhood AS n ON n.dr3_source_id = u.sid
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = n.source_id
LEFT OUTER JOIN gaiadr4.vari_long_period_variable AS lpv ON lpv.source_id = n.source_id
LEFT OUTER JOIN external.xgboost_table1 AS x ON x.source_id = n.source_id"""


def call(chunk):
    t = Table({"sid": chunk}); b = io.BytesIO(); t.write(b, format="votable")
    r = requests.post(URL, timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable",
                      UPLOAD="ids,param:ids", QUERY=Q), files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    if "QUERY_STATUS" in r.text[:3000] and "ERROR" in r.text[:3000]:
        raise RuntimeError(r.text[:300])
    tab = parse_single_table(io.BytesIO(r.content)).to_table()
    df = tab.to_pandas()
    for c in df.columns:  # array columns -> python lists for parquet
        if df[c].dtype == object:
            df[c] = df[c].apply(lambda v: None if v is None else (list(np.asarray(v).ravel().astype(float))
                                                                  if np.ndim(v) else v))
    return df


def job(i, chunk, depth=0):
    f = out / f"g{i}.parquet"
    if f.exists():
        return 0
    for k in range(4):
        try:
            call(chunk).to_parquet(f); return 0
        except Exception as e:
            print("fail", i, len(chunk), str(e)[:120], flush=True); time.sleep(10 * (k + 1))
    if depth < 2 and len(chunk) > 200:
        h = len(chunk) // 2
        return job(f"{i}a", chunk[:h], depth + 1) + job(f"{i}b", chunk[h:], depth + 1)
    return len(chunk)


chunks = np.array_split(ids, len(ids) // 2500 + 1)
with ThreadPoolExecutor(4) as ex:
    lost = sum(ex.map(lambda ic: job(*ic), enumerate(chunks)))
print("ids in failed chunks:", lost)
