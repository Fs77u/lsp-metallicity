"""Epoch astrometry, one star per GET (multi-star POSTs are ~10x slower), 8 parallel.
Output /home/user/work/rv/raw/ast1/{source_id}.csv"""
import sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd, requests
D = Path("/home/user/work/rv/raw/ast1"); D.mkdir(parents=True, exist_ok=True)
def get(sid):
    f = D / f"{sid}.csv"
    if f.exists() and f.stat().st_size > 500:
        return
    for k in range(5):
        try:
            r = requests.get("https://gea.esac.esa.int/data-server/data", timeout=180, params=dict(
                ID=f"Gaia DR4 {sid}", RETRIEVAL_TYPE="EPOCH_ASTROMETRY", LINKING_PARAMETER="SOURCE_ID", FORMAT="csv"))
            if r.status_code == 200 and r.content[:12] == b"solution_id,":
                f.write_bytes(r.content); print("ok", sid, flush=True); return
            print("bad", sid, r.status_code, r.content[:20], flush=True)
        except requests.RequestException as e:
            print("err", sid, type(e).__name__, flush=True)
        time.sleep(5 * (k + 1))
ids = pd.read_csv(sys.argv[1]).source_id.tolist()
with ThreadPoolExecutor(8) as ex:
    list(ex.map(get, ids))
