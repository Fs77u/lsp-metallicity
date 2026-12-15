"""全天の星密度: HEALPix level7 (約0.21平方度) x G等級1等刻みの星数 (Gaia DR4 gaia_source)
使い方: python anomaly/scripts/fetch_density.py 出力フォルダ   → その後 crowding.py で1表にまとめる
TAP匿名60秒制限→source_id範囲(=空の区画)で分割、落ちたら半分に割る。8並列で約10分。"""
import io, sys, requests, pandas as pd, os
from concurrent.futures import ThreadPoolExecutor
U = 34359738368 * 1024
N7 = 12 * 4**7
OUT = sys.argv[1] if len(sys.argv) > 1 else "/tmp/dens"
os.makedirs(OUT, exist_ok=True)
def run(a, b):
    f = f"{OUT}/{a}_{b}.csv"
    if os.path.exists(f): return
    q = (f"select gaia_healpix_index(7, source_id) as hp7, floor(phot_g_mean_mag) as gm, count(*) as n "
         f"from gaiadr4.gaia_source where source_id between {a*U} and {b*U-1} group by hp7, gm")
    for _ in range(2):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=120)
            if r.ok and r.text.startswith("hp7"):
                open(f, "w").write(r.text); return
        except Exception as e:
            pass
    if b - a <= 1:
        print("FAIL", a, flush=True); return
    m = (a + b) // 2
    run(a, m); run(m, b)
step = 1000
with ThreadPoolExecutor(8) as ex:
    list(ex.map(lambda a: run(a, min(a + step, N7)), range(0, N7, step)))
print("done")
