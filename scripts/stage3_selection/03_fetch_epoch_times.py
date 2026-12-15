"""Download the Gaia DR4 FoV transit times of each host star.

DR4 epoch photometry (DataLink EPOCH_PHOTOMETRY) answered HTTP 500 on
2026-12-15, but EPOCH_ASTROMETRY works and lists every FoV transit with its
CCD observation times, which is all the injection test needs from the real
data: the actual sampling pattern of each star.
One GET per star (~13 s), 12 in parallel. Resumable.

Usage:  python scripts/stage3_selection/03_fetch_epoch_times.py HOSTS.csv OUTDIR
Output: OUTDIR/{source_id}.npy  (sorted transit times, days, TCB since J2010)
"""
import io
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

URL = "https://gea.esac.esa.int/data-server/data"


def transit_times(text):
    d = pd.read_csv(io.StringIO(text), comment="#", usecols=["transit_id", "obs_time_tcb"])
    t = []
    for v in d["obs_time_tcb"]:
        a = np.array([float(x) for x in str(v).strip("()").split(",") if x.strip() not in ("", "NaN", "null")])
        a = a[np.isfinite(a)]
        if len(a):
            t.append(np.median(a) / 86400e9)
    return np.sort(np.array(t))


def get(sid, out):
    f = f"{out}/{sid}.npy"
    if os.path.exists(f):
        return 1
    for k in range(4):
        try:
            r = requests.get(URL, params=dict(RETRIEVAL_TYPE="EPOCH_ASTROMETRY", ID=sid,
                                              RELEASE="Gaia DR4", FORMAT="csv"), timeout=180)
            if r.ok and r.text.startswith("solution_id"):
                np.save(f, transit_times(r.text))
                return 1
        except Exception:
            pass
        time.sleep(15 * (k + 1))
    print("FAIL", sid, flush=True)
    return 0


def main():
    ids = pd.read_csv(sys.argv[1]).source_id.astype("int64").tolist()
    out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    nw = int(os.environ.get("NW", 12))
    t0 = time.time()
    with ThreadPoolExecutor(nw) as ex:
        for i, ok in enumerate(ex.map(lambda s: get(s, out), ids)):
            if i % 100 == 0:
                print(i, f"{time.time() - t0:.0f}s", flush=True)
    print("done", len(ids))


if __name__ == "__main__":
    main()
