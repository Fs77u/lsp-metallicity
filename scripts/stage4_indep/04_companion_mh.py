"""Stage 4D, step 4: metallicities of wide-binary companion candidates (real and control) and of the LPVs.

TAP upload of source_ids (<=3000 per sync call): Andrae+2023 XGBoost [M/H] (external.xgboost_table1; DR3 id =
DR4 id for most bright stars), DR4 GSP-Spec (gaiadr4.ap_rvs: mh_gspspec, flags_gspspec), and whether the
source is itself a DR4 LPV (any score). Output: data/wb/companion_mh.parquet
"""
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
WB = ROOT / "data" / "wb"
Q = """SELECT u.sid AS source_id, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost, x.in_training_sample,
 r.mh_gspspec, r.flags_gspspec, r.teff_gspspec, r.logg_gspspec, lpv.score_lpv AS c_score_lpv
FROM tap_upload.ids AS u
LEFT OUTER JOIN external.xgboost_table1 AS x ON x.source_id=u.sid
LEFT OUTER JOIN gaiadr4.ap_rvs AS r ON r.source_id=u.sid
LEFT OUTER JOIN gaiadr4.vari_long_period_variable AS lpv ON lpv.source_id=u.sid"""


def call(chunk):
    t = Table({"sid": np.asarray(chunk, dtype=np.int64)})
    b = io.BytesIO()
    t.write(b, format="votable")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=Q),
                      files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    if 'value="ERROR"' in r.text[:3000]:
        raise RuntimeError(r.text[:300])
    return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()


def job(chunk):
    for k in range(5):
        try:
            return call(chunk)
        except Exception as e:
            print("retry", len(chunk), str(e)[:100], flush=True)
            time.sleep(10 * (k + 1))
    raise RuntimeError("failed")


def main():
    ids = set()
    for mode in ("real", "shift"):
        c = pd.read_parquet(WB / f"cand_{mode}.parquet")
        ids |= set(c.c_source_id[c.c_phot_g_mean_mag < 17.65])
    ids |= set(pd.read_parquet(WB / "lpv_near.parquet").source_id)
    ids = np.array(sorted(ids), dtype=np.int64)
    chunks = np.array_split(ids, len(ids) // 3000 + 1)
    print(len(ids), "ids,", len(chunks), "calls", flush=True)
    with ThreadPoolExecutor(4) as ex:
        parts = list(ex.map(job, chunks))
    d = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    d.to_parquet(WB / "companion_mh.parquet")
    print(len(d), "rows; xgb", d.mh_xgboost.notna().sum(), "gspspec", d.mh_gspspec.notna().sum())


if __name__ == "__main__":
    main()
