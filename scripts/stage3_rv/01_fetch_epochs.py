"""Download Gaia DR4 epoch RVs (EPOCH_PARAMETERS_RVS_SINGLE) and epoch photometry
for the stars selected by 00_select.py, via the DataLink data server.
~2 s per star per product; 6 parallel requests of 25 stars. Resumable.
Output: /home/user/work/rv/raw/{tag}[T]_{chunk}.zip  (T = from a target csv)
"""
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

W = Path("/home/user/work/rv")
RAW = W / "raw"
URL = "https://gea.esac.esa.int/data-server/data"
TYPES = {"rv": "EPOCH_PARAMETERS_RVS_SINGLE", "ph": "EPOCH_PHOTOMETRY", "ast": "EPOCH_ASTROMETRY"}


def job(args):
    tag, i, ids = args
    f = RAW / f"{tag}_{i:04d}.zip"
    if f.exists() and f.stat().st_size > 1000:
        return
    p = dict(ID=",".join(f"Gaia DR4 {s}" for s in ids), RETRIEVAL_TYPE=TYPES[tag],
             LINKING_PARAMETER="SOURCE_ID", FORMAT="csv")
    for k in range(6):
        try:
            r = requests.post(URL, data=p, timeout=900)
            if r.status_code == 200 and r.content[:2] == b"PK":
                f.write_bytes(r.content)
                print(tag, i, "ok", len(r.content), flush=True)
                return
            print(tag, i, "status", r.status_code, flush=True)
        except requests.RequestException as e:
            print(tag, i, "err", type(e).__name__, flush=True)
        time.sleep(10 * (k + 1))


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    # usage: 01_fetch_epochs.py TAG [TARGET_CSV] [MAX_CHUNKS]
    tag = sys.argv[1] if len(sys.argv) > 1 else "rv"
    if len(sys.argv) > 2 and sys.argv[2]:
        ids = pd.read_csv(sys.argv[2]).source_id.tolist()
        pre = tag + "T"
    else:
        s = pd.read_parquet(W / "sample.parquet")
        ids = s.loc[s.sel_lsp | s.sel_mira, "source_id"].tolist()
        pre = tag
    chunks = [ids[i:i + 25] for i in range(0, len(ids), 25)]
    if len(sys.argv) > 3:
        chunks = chunks[:int(sys.argv[3])]
    TYPES[pre] = TYPES[tag]
    jobs = [(pre, i, c) for i, c in enumerate(chunks)]
    with ThreadPoolExecutor(6) as ex:
        list(ex.map(job, jobs))


if __name__ == "__main__":
    main()
