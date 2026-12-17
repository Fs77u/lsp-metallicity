"""Missing giants, step 1b: the same Gaia DR3 x XGBoost columns for UCC open-cluster member candidates (T3),
via TAP uploads of source_ids (the quarter-sky field sample would miss most clusters).

Candidates: UCC members (github.com/ucc23/UCC assets/, version clusters_26061511) with probs >= 0.7,
BP-RP > 0.9, G - 0.8 A_V - 5 log10(d_cl/10) < 3.5, d_cl < 4 kpc.
Usage: python 01b_fetch_clusters.py <UCC assets dir>   ->  data/ucc_members_xgb.parquet
"""
import glob
import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io.votable import parse_single_table
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "missing_giants" / "data"
CACHE = D / "chunks_ucc"
Q = """SELECT g.source_id, g.l, g.b, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.phot_bp_mean_mag,
 g.phot_rp_mean_mag, g.phot_g_mean_flux_over_error, g.phot_g_n_obs, g.phot_rp_mean_flux_over_error, g.phot_rp_n_obs,
 g.ruwe, g.phot_variable_flag, g.non_single_star, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost
FROM tap_upload.ids AS u JOIN external.xgboost_table1 AS x ON x.source_id=u.sid
JOIN gaiadr3.gaia_source AS g ON g.source_id=x.source_id
WHERE x.logg_xgboost < 3.8"""


def call(chunk):
    t = Table({"sid": chunk})
    b = io.BytesIO()
    t.write(b, format="votable")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=Q),
                      files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    if "QUERY_STATUS" in r.text[:3000] and "ERROR" in r.text[:3000]:
        raise RuntimeError(r.text[:300])
    return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()


def job(i, chunk, depth=0):
    f = CACHE / f"{i}.parquet"
    if f.exists():
        return
    for _ in range(3):
        try:
            call(chunk).to_parquet(f)
            return
        except Exception as e:  # noqa: BLE001
            print("fail", i, len(chunk), str(e)[:100], flush=True)
            time.sleep(5)
    if depth < 3:
        h = len(chunk) // 2
        job(f"{i}a", chunk[:h], depth + 1)
        job(f"{i}b", chunk[h:], depth + 1)


def main():
    assets = sys.argv[1]
    CACHE.mkdir(parents=True, exist_ok=True)
    m = pd.concat([pd.read_csv(f) for f in glob.glob(f"{assets}/members/*.csv.gz")])
    c = pd.read_csv(f"{assets}/clusters_26061511.csv.gz")
    c["fn"] = c.fnames.str.split(";").str[0]
    m = m.merge(c[["fn", "dist_plx_pc", "av"]], left_on="name", right_on="fn", how="left")
    mg = m.Gmag - 0.8 * m.av - 5 * np.log10(m.dist_plx_pc / 10)
    s = m[(m.probs >= 0.7) & (m["BP-RP"] > 0.9) & (mg < 3.5) & (m.dist_plx_pc < 4000)]
    ids = np.unique(s.Source.astype(np.int64))
    chunks = np.array_split(ids, len(ids) // 2500 + 1)
    print(len(ids), "ids in", len(chunks), "chunks", flush=True)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(lambda ic: job(*ic), enumerate(chunks)))
    df = pd.concat([pd.read_parquet(f) for f in CACHE.glob("*.parquet")], ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    df = df.drop_duplicates("source_id")
    df.to_parquet(D / "ucc_members_xgb.parquet")
    print("rows", len(df))


if __name__ == "__main__":
    main()
