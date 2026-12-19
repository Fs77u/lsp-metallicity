"""Gaia DR4 epoch G photometry (datalink, DATAMODEL_STANDARD) for every universe giant, 40 ids per request.
Saves one parquet per batch with source_id, t, g_mag, g_foe. Resumable. Usage: python fetch_epoch.py universe.parquet OUTDIR"""
import os, sys, time, io, zipfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
u = pd.read_parquet(sys.argv[1]); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
ids = u.source_id.astype(np.int64).drop_duplicates().sample(frac=1, random_state=7).to_numpy(); batches = np.array_split(ids, len(ids) // 20 + 1)  # random order, 20 per request
def get(ib):
    i, b = ib; f = f"{out}/b{i:04d}.parquet"
    if os.path.exists(f): return
    for k in range(5):
        try:
            r = requests.get("https://gea.esac.esa.int/data-server/data", timeout=300, params=dict(
                RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", ID=",".join(map(str, b)), RELEASE="Gaia DR4", FORMAT="csv",
                DATA_STRUCTURE="DATAMODEL_STANDARD"))
            r.raise_for_status(); z = zipfile.ZipFile(io.BytesIO(r.content)); parts = []
            for n in z.namelist():
                d = pd.read_csv(z.open(n), comment="#", usecols=["source_id", "g_obs_time", "g_mag", "g_flux_over_error"])
                parts.append(d)
            d = pd.concat(parts) if parts else pd.DataFrame(columns=["source_id", "g_obs_time", "g_mag", "g_flux_over_error"])
            d.to_parquet(f); return
        except Exception as e:  # noqa: BLE001
            print("retry", i, str(e)[:60], flush=True); time.sleep(15 * (k + 1))
    print("FAIL", i, flush=True)
with ThreadPoolExecutor(int(os.environ.get("NW", 6))) as ex:
    for j, _ in enumerate(ex.map(get, enumerate(batches))):
        if j % 20 == 0: print(j, len(batches), time.strftime("%H:%M:%S"), flush=True)
print("done")
