"""Gaia DR4 個別測光(光度曲線)を候補ごとに取得する

使い方: python anomaly/scripts/epoch_phot.py 候補表.csv 出力フォルダ
datalink の DATA_STRUCTURE は DATAMODEL_STANDARD（INDIVIDUAL は廃止）。1件約15秒→6並列。
"""
import os, sys, time, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
ids = pd.read_csv(sys.argv[1]).source_id.astype("int64").tolist()
out = sys.argv[2]; os.makedirs(out, exist_ok=True)
URL = "https://gea.esac.esa.int/data-server/data"
def get(i):
    f = f"{out}/{i}.csv"
    if os.path.exists(f) and os.path.getsize(f) > 300: return
    for _ in range(3):
        try:
            r = requests.get(URL, params=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", ID=i, RELEASE="Gaia DR4",
                                              FORMAT="csv", DATA_STRUCTURE="DATAMODEL_STANDARD"), timeout=120)
            if r.ok and r.text.startswith("solution_id"):
                open(f, "w").write(r.text); return
        except Exception:
            pass
        time.sleep(20)  # サーバが500を返す時間帯があるので間をあける
    print("FAIL", i, flush=True)
import time
NW = int(os.environ.get("NW", 6))
with ThreadPoolExecutor(NW) as ex:
    list(ex.map(get, ids))
print("done", len(ids))
