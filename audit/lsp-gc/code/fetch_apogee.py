"""DR4 LPV arrays + DR3 photometry for the APOGEE stage4 table. Usage: python fetch_apogee.py STAGE4.parquet OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
s = pd.read_parquet(sys.argv[1]); out = Path(sys.argv[2]); ids = np.unique(s.source_id.astype(np.int64))
URL = "https://gea.esac.esa.int/tap-server/tap/sync"
Q = "SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_bp_amplitude, model_rp_amplitude, model_rv_amplitude, model_rv_frequency FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})"
def run(ch):
    for k in range(4):
        try:
            r = requests.post(URL, timeout=180, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:150], flush=True); time.sleep(3 * (k + 1))
with ThreadPoolExecutor(4) as ex: parts = list(ex.map(run, [ids[i:i + 400] for i in range(0, len(ids), 400)]))
print("failed", sum(p is None for p in parts)); D = pd.concat([p for p in parts if p is not None]); D.to_parquet(out / "apogee_lpv_bands.parquet"); print(len(D))
