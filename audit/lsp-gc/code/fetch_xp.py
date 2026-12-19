"""XP metallicities (Andrae+2023) for all source_ids. Usage: python fetch_xp.py OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
out = Path(sys.argv[1]); ids = np.unique(pd.read_parquet(out / "lpv_bands.parquet").source_id.astype(np.int64))
Q = "SELECT source_id, mh_xgboost, teff_xgboost, logg_xgboost FROM external.xgboost_table1 WHERE source_id IN ({})"
def run(ch):
    for k in range(4):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=180, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:150], flush=True); time.sleep(3 * (k + 1))
with ThreadPoolExecutor(4) as ex: parts = list(ex.map(run, [ids[i:i + 400] for i in range(0, len(ids), 400)]))
print("failed", sum(p is None for p in parts)); D = pd.concat([p for p in parts if p is not None]); D.to_parquet(out / "xp.parquet"); print(len(D), D.mh_xgboost.notna().sum())
