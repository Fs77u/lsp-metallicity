"""LSP強(A_LSP>0.1)×AllWISE の星について Gaia アーカイブから追加情報を取る。
1. XGBoost [M/H]（Andrae+2023, external.xgboost_table1）と GSP-Spec [M/H]（厳格フラグ版も）
（近傍星の数は fetch_neighbors.py）
出力: /mnt/project-files/anomaly-data/noexcess_xgboost.csv
"""
import io, sys, time
import numpy as np, pandas as pd, requests

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
A = "/mnt/project-files/anomaly-data/"


def q(adql, tries=4):
    for i in range(tries):
        try:
            r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql), timeout=120)
            if r.ok:
                return pd.read_csv(io.StringIO(r.text), dtype={"flags_gspspec": str})  # 先頭の0を落とさない
            print("HTTP", r.status_code, r.text[:200], flush=True)
        except requests.RequestException as e:
            print("err", e, flush=True)
        time.sleep(5 * 2 ** i)
    raise RuntimeError("TAP failed")


L = pd.read_csv(A + "lsp_all.csv.gz")
ids = L.loc[(L.ampG_long > 0.1) & L.ir_excess.notna(), "source_id"].astype("int64").tolist()
print(len(ids))
xg = []
for k in range(0, len(ids), 500):
    lst = ",".join(map(str, ids[k:k + 500]))
    xg.append(q(f"select source_id, mh_xgboost, teff_xgboost, logg_xgboost from external.xgboost_table1 where source_id in ({lst})"))
sp = []
for k in range(0, len(ids), 500):
    lst = ",".join(map(str, ids[k:k + 500]))
    sp.append(q(f"select source_id, mh_gspspec_calib as mh_gspspec, flags_gspspec from gaiadr4.ap_rvs where source_id in ({lst})"))
X = pd.DataFrame({"source_id": ids}).merge(pd.concat(xg), on="source_id", how="left").merge(pd.concat(sp), on="source_id", how="left")
f = X.flags_gspspec.fillna("").astype(str)
X["mh_gspspec_strict"] = X.mh_gspspec.where((f.str.len() >= 13) & (f.str[:13] == "0" * 13))  # 本線と同じ厳格フラグ
X.to_csv(A + "noexcess_xgboost.csv", index=False)
print("xgboost", X.mh_xgboost.notna().sum(), "gspspec strict", X.mh_gspspec_strict.notna().sum(), "/", len(X))
