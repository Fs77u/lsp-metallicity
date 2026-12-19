"""DR4 LPV Fourier rows for the 1,399 GALAH sample stars (same query as audit/followup3/h02_lpv_lookup.py).
Usage: python fetch_galah_lpv.py h03_sample.parquet OUT.parquet"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse_single_table
g = pd.read_parquet(sys.argv[1]); ids = np.unique(g.source_id.dropna().astype(np.int64))
Q = ("SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_rv_amplitude "
     "FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})")
parts = []
for ch in np.array_split(ids, len(ids) // 300 + 1):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
L = pd.concat(parts, ignore_index=True).rename(columns=str.lower)
for c in L.columns:
    if L[c].dtype == object:
        L[c] = L[c].apply(lambda v: None if v is None else (list(np.asarray(v).ravel().astype(float)) if np.ndim(v) else v))
L.to_parquet(sys.argv[2]); print(len(ids), "ids", len(L), "rows")
