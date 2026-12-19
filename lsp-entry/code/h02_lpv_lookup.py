"""DR4 LPV rows for GALAH giants passing the quality cuts, looked up by id (DR4 id = DR3 id for >99% of sources).
Usage: python h02_lpv_lookup.py GALAH.parquet OUT.parquet"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse_single_table
g = pd.read_parquet(sys.argv[1])
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
ids = np.unique(g.gaiadr3_source_id[q].astype(np.int64))
print(len(ids), "ids", flush=True)
Q = ("SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_rv_amplitude "
     "FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})")
def one(ch):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status()
            return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
    raise RuntimeError("failed")
with ThreadPoolExecutor(4) as ex:
    res = list(ex.map(one, np.array_split(ids, len(ids) // 400 + 1)))
L = pd.concat(res, ignore_index=True).rename(columns=str.lower)
for c in L.columns:
    if L[c].dtype == object:
        L[c] = L[c].apply(lambda v: None if v is None else (list(np.asarray(v).ravel().astype(float)) if np.ndim(v) else v))
L.to_parquet(sys.argv[2]); print(len(L), "LPV rows;", int((L.score_lpv >= 3).sum()), "score>=3")
