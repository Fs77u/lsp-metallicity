"""ASAS-SN Photometry Database (asas-sn.osu.edu/photometry) V light curves for every universe giant.
Nearest ASAS-SN source within 0.25 arcmin. Resumable. Usage: python fetch_asassn.py universe.parquet OUTDIR"""
import os, sys, time, json, io
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
u = pd.read_parquet(sys.argv[1]); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
S = requests.Session()
def get(row):
    sid, ra, dec = int(row.source_id), float(row.ra), float(row.dec)
    f = f"{out}/{sid}.csv"; fn = f"{out}/{sid}.none"
    if os.path.exists(f) or os.path.exists(fn): return
    for k in range(4):
        try:
            r = S.get("https://asas-sn.osu.edu/photometry.json", params=dict(ra=ra, dec=dec, radius=0.25), timeout=60)
            r.raise_for_status(); res = r.json().get("results", [])
            if not res:
                open(fn, "w").write("none"); return
            d = [np.hypot((x["raj2000"] - ra) * np.cos(np.radians(dec)), x["dej2000"] - dec) for x in res]
            x = res[int(np.argmin(d))]
            c = S.get(x["link"].replace(".json", ".csv"), timeout=90); c.raise_for_status()
            meta = "# " + json.dumps({k2: x[k2] for k2 in ("raj2000", "dej2000", "epochs", "mean_vmag", "rms", "blend")} | {"sep_deg": float(min(d))}) + "\n"
            open(f, "w").write(meta + c.text); return
        except Exception as e:  # noqa: BLE001
            time.sleep(5 * (k + 1))
    print("FAIL", sid, flush=True)
rows = list(u[["source_id", "ra", "dec"]].sample(frac=1, random_state=20261219).itertuples(index=False))  # random order: partial download = random subset
with ThreadPoolExecutor(int(os.environ.get("NW", 8))) as ex:
    for i, _ in enumerate(ex.map(get, rows)):
        if i % 500 == 0: print(i, time.strftime("%H:%M:%S"), flush=True)
print("done")
