"""PREREG8: GALAH DR4 mass, age for the giants (by sobject_id ranges via gaiadr3_source_id IN lists). Usage: python fetch_mass.py galah_raw.parquet OUT.parquet"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
g = pd.read_parquet(sys.argv[1]); ids = g.sobject_id.dropna().astype(np.int64).unique()
Q = "SELECT sobject_id, mass, age, lbol FROM galah_dr4.mainstartable WHERE sobject_id IN ({})"
def one(ch):
    for k in range(6):
        try:
            r = requests.post("https://datacentral.org.au/vo/tap/sync", timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch))), MAXREC=100000))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception: time.sleep(5 * (k + 1))
    raise RuntimeError
with ThreadPoolExecutor(4) as ex: S = pd.concat(list(ex.map(one, np.array_split(ids, len(ids) // 500 + 1))))
S.to_parquet(sys.argv[2]); print(len(S))
