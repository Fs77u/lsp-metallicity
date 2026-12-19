"""Fetch Gaia DR4 G-band epoch photometry via datalink, in batches, resumable.
Usage: python ep1_fetch.py SAMPLE.parquet OUTDIR [NWORKERS] [BATCH]"""
import io, sys, time, zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd, requests
s = pd.read_parquet(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
nw = int(sys.argv[3]) if len(sys.argv) > 3 else 4; B = int(sys.argv[4]) if len(sys.argv) > 4 else 50
ids = s.gaiadr3_source_id.astype("int64").tolist(); batches = [ids[i:i + B] for i in range(0, len(ids), B)]
import os
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error", "transit_proc_flags"] + (["rp_obs_time", "rp_flux", "rp_flux_error", "bp_obs_time", "bp_flux", "bp_flux_error"] if os.environ.get("XP") == "1" else [])
def one(k):
    f = out / f"b{k:05d}.parquet"
    if f.exists():
        return k, "skip"
    url = "https://gea.esac.esa.int/data-server/data"
    for t in range(6):
        try:
            r = requests.post(url, data={"ID": ",".join(f"Gaia DR4 {i}" for i in batches[k]), "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
                                         "FORMAT": "csv"}, timeout=600)
            r.raise_for_status()
            if r.content[:2] == b"PK":
                z = zipfile.ZipFile(io.BytesIO(r.content)); dfs = [pd.read_csv(z.open(n), usecols=lambda c: c in COLS) for n in z.namelist()]
                d = pd.concat(dfs) if dfs else pd.DataFrame(columns=COLS)
            elif r.content.strip():
                d = pd.read_csv(io.BytesIO(r.content), usecols=lambda c: c in COLS)
            else:
                d = pd.DataFrame(columns=COLS)
            d.to_parquet(f); return k, len(d)
        except Exception as e:  # noqa: BLE001
            time.sleep(10 * (t + 1)); err = repr(e)[:200]
    return k, "FAIL " + err
t0 = time.time()
with ThreadPoolExecutor(nw) as ex:
    for i, (k, st) in enumerate(ex.map(one, range(len(batches)))):
        if i % 10 == 0 or str(st).startswith("FAIL"):
            print(i, len(batches), k, st, f"{time.time()-t0:.0f}s", flush=True)
