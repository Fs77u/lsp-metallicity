"""Stage 4 (APOGEE), step 1: DR4 LPV rows (score>=3) for APOGEE DR17 stars, via a TAP upload of
APOGEE source_ids (cool/red preselection: J-K>0.8 or TEFF<4300). ~4000 ids per sync call (<60 s limit)."""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
W = Path("/home/user/work"); out = W / "rows"; out.mkdir(exist_ok=True)
a = pd.read_parquet(W / "allstar_slim.parquet")
ok = a.GAIAEDR3_SOURCE_ID > 0
ids = np.unique(a.GAIAEDR3_SOURCE_ID[ok & (((a.J - a.K) > 0.8) | a.TEFF.between(1, 4300))])
Q = """SELECT lpv.*, gs.ra, gs.dec, gs.l, gs.b, gs.parallax, gs.parallax_error, gs.parallax_over_error, gs.ruwe,
 gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.phot_g_n_obs, x.mh_xgboost
FROM tap_upload.ids AS u JOIN gaiadr4.vari_long_period_variable AS lpv ON lpv.source_id=u.sid
JOIN gaiadr4.gaia_source AS gs ON gs.source_id=lpv.source_id
LEFT OUTER JOIN external.xgboost_table1 AS x ON x.source_id=lpv.source_id
WHERE lpv.score_lpv>=3"""


def call(chunk):
    t = Table({"sid": chunk}); b = io.BytesIO(); t.write(b, format="votable")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=Q),
                      files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    tab = parse_single_table(io.BytesIO(r.content)).to_table()
    if "QUERY_STATUS" in r.text[:3000] and "ERROR" in r.text[:3000]:
        raise RuntimeError(r.text[:300])
    return tab.to_pandas()


def job(i, chunk, depth=0):
    f = out / f"{i}.parquet"
    if f.exists():
        return
    for k in range(3):
        try:
            call(chunk).to_parquet(f); return
        except Exception as e:
            print("fail", i, len(chunk), str(e)[:100], flush=True); time.sleep(5)
    if depth < 3:
        h = len(chunk) // 2
        job(f"{i}a", chunk[:h], depth + 1); job(f"{i}b", chunk[h:], depth + 1)


chunks = np.array_split(ids, len(ids) // 3000 + 1)
print(len(ids), "ids in", len(chunks), "chunks", flush=True)
with ThreadPoolExecutor(4) as ex:
    list(ex.map(lambda ic: job(*ic), enumerate(chunks)))
