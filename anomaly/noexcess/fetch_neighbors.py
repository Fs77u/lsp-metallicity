"""ちり無しLSP星(NX)と対照(赤外超過ありEXから無作為400)について、半径6秒角(≒W3ビーム)内の Gaia DR4 近傍星を数える。
星ごとのコーン検索（結合検索は60秒制限で落ちるため）。出力: /mnt/project-files/anomaly-data/noexcess_neighbors.csv
使い方: python anomaly/noexcess/fetch_neighbors.py <ids.csv>  （列 source_id, ra, dec）"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd, requests

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def cone(row):
    sid, ra, dec, g = row
    q = (f"select count(*) as n_nb6, min(phot_g_mean_mag) as gmin_nb6 from gaiadr4.gaia_source "
         f"where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},6.0/3600)) and source_id != {sid}")
    for i in range(4):
        try:
            r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=90)
            if r.ok:
                d = pd.read_csv(io.StringIO(r.text)).iloc[0]
                return dict(source_id=sid, n_nb6=int(d.n_nb6), dg_nb6=d.gmin_nb6 - g)
        except requests.RequestException:
            pass
        time.sleep(5 * 2 ** i)
    return dict(source_id=sid)


T = pd.read_csv(sys.argv[1])
with ThreadPoolExecutor(10) as ex:
    out = list(ex.map(cone, T[["source_id", "ra", "dec", "phot_g_mean_mag"]].itertuples(index=False)))
pd.DataFrame(out).to_csv("/mnt/project-files/anomaly-data/noexcess_neighbors.csv", index=False)
print("done", len(out))
