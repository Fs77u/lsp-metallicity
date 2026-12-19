"""PREREG7 data: ruwe and RV-scatter columns from DR4 gaia_source for GALAH giant ids. Usage: python fetch_bin.py galah_gsrc.parquet OUT.parquet"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
ids = pd.read_parquet(sys.argv[1]).source_id.astype(np.int64).unique()
Q = "SELECT source_id, ruwe, rv_renormalised_gof, rv_nb_transits, rv_single_outlier_probability, radial_velocity_error FROM gaiadr4.gaia_source WHERE source_id IN ({})"
def one(ch):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception: time.sleep(8 * (k + 1))
    raise RuntimeError
with ThreadPoolExecutor(6) as ex: S = pd.concat(list(ex.map(one, np.array_split(ids, len(ids) // 400 + 1))))
S.to_parquet(sys.argv[2]); print(len(S))
