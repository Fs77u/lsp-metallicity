"""CDS(SIMBAD/VSX)停止中の代用「既知チェック」: Gaia アーカイブ内の表だけで照合する

使い方: python anomaly/scripts/known_gaia.py lpv|near|lsp
出力: anomaly/known/{name}_known.csv

付ける列:
  dr3_id            … gaiadr4.dr3_neighbourhood の probable_match（DR3 で同じ天体）
  hip / tyc         … Hipparcos / Tycho-2 に載る明るい星（＝名前付きで研究済みのことが多い）
  dr3_vari_class    … Gaia DR3 の変光星分類（既に変光星として公表済み）
  dr3_lpv           … Gaia DR3 長周期変光星カタログに載っている
  dr4_vari_class    … Gaia DR4 の変光星分類
  gcns              … Gaia 近傍星カタログ(GCNS, 100pc)に載っている
  fidelity_v2, nn2  … Rybizki+2022 の「偽天体らしさ」と、2等以上明るい隣の星までの距離(″)
  lamost_class      … LAMOST DR9 にスペクトルがある（分類）
  known_proxy       … 上を総合した代用ランク: catalogued_bright(HIP/Tycho) / catalogued_var(DR3変光星・LAMOSTスペクトル) / gaia_only
                      GCNS は「100pc以内の星の名簿」で特異さの既知を意味しないのでランクには使わない
注意: SIMBAD の文献数による「研究済みか」の判定の代わりにはならない（あくまで代用）
"""
import io, sys, time, requests, pandas as pd

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
def q(query):
    for a in range(6):  # アーカイブが一時的に 503 を返すことがあるので待って再試行
        r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query), timeout=120)
        if r.status_code not in (500, 502, 503):
            break
        time.sleep(30)
    r.raise_for_status()
    if not r.text.startswith(tuple("abcdefghijklmnopqrstuvwxyz_")):
        raise RuntimeError(r.text[:800])
    return pd.read_csv(io.StringIO(r.text))

name = sys.argv[1]
src = f"{name}_screened"
top = pd.read_csv(f"anomaly/data/{src}.csv")
ids = ",".join(str(int(i)) for i in top.source_id)

m = q(f"select source_id, dr3_source_id, angular_distance from gaiadr4.dr3_neighbourhood "
      f"where source_id in ({ids}) and probable_match='true'")
m = m.sort_values("angular_distance").drop_duplicates("source_id").rename(columns={"dr3_source_id": "dr3_id"})
out = top[["source_id"]].merge(m[["source_id", "dr3_id"]], on="source_id", how="left")
d3 = ",".join(str(int(i)) for i in m.dr3_id)

def add(df, key, cols):
    global out
    df = df.drop_duplicates(key)
    out = out.merge(df[[key] + cols], on=key, how="left")

add(q(f"select source_id as dr3_id, original_ext_source_id as hip from gaiadr3.hipparcos2_best_neighbour where source_id in ({d3})"), "dr3_id", ["hip"])
add(q(f"select source_id as dr3_id, original_ext_source_id as tyc from gaiadr3.tycho2tdsc_merge_best_neighbour where source_id in ({d3})"), "dr3_id", ["tyc"])
add(q(f"select source_id as dr3_id, best_class_name as dr3_vari_class from gaiadr3.vari_classifier_result where source_id in ({d3})"), "dr3_id", ["dr3_vari_class"])
l3 = q(f"select source_id as dr3_id, frequency from gaiadr3.vari_long_period_variable where source_id in ({d3})")
out["dr3_lpv"] = out.dr3_id.isin(l3.dr3_id)
add(q(f"select source_id, classifier_best_class_name as dr4_vari_class from gaiadr4.vari_classifier_result where source_id in ({ids})"), "source_id", ["dr4_vari_class"])
g = q(f"select source_id as dr3_id from external.gaiaedr3_gcns_main_1 where source_id in ({d3})")
out["gcns"] = out.dr3_id.isin(g.dr3_id)
add(q(f"select source_id as dr3_id, fidelity_v2, dist_nearest_neighbor_at_least_2_brighter as nn2, "
      f"dist_nearest_neighbor_at_least_0_brighter as nn0 from external.gaiaedr3_spurious where source_id in ({d3})"), "dr3_id",
    ["fidelity_v2", "nn2", "nn0"])
try:  # LAMOST は gp_id が Gaia DR3 source_id
    add(q(f"select gp_id as dr3_id, class as lamost_class, subclass as lamost_subclass from external.lamost_dr9_lrs where gp_id in ({d3})"),
        "dr3_id", ["lamost_class", "lamost_subclass"])
except Exception as e:
    print("LAMOST 照合失敗:", str(e)[:200])

def rank(r):
    if pd.notna(r.hip) or pd.notna(r.tyc):
        return "catalogued_bright"
    if pd.notna(r.dr3_vari_class) or r.dr3_lpv or pd.notna(r.get("lamost_class")):
        return "catalogued_var"
    return "gaia_only"
out["known_proxy"] = out.apply(rank, axis=1)
out.to_csv(f"anomaly/known/{name}_known.csv", index=False)
print(name, len(out), out.known_proxy.value_counts().to_dict())
print(out.dr3_vari_class.value_counts().head(8).to_dict())
