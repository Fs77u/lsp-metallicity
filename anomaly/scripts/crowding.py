"""混雑度: fetch_density.py の区画別・等級別星数から、各星の周りの「混雑度」を出す

使い方(表づくり): python anomaly/scripts/crowding.py 区画フォルダ  → anomaly/data/dens_hp7.parquet
関数 crowd_features(source_id, G) を features_iforest.py から使う。
  crowd_dens   … log10 そこの全星密度 [個/平方分]
  crowd_contam … log10 半径3″以内にいると期待される「自分より2等暗い星まで含めた」星の数
                 （RVSスペクトルや像への隣の星の混入の起こりやすさの目安）
"""
import glob, os, sys
import numpy as np
import pandas as pd

U = 34359738368 * 1024          # source_id → HEALPix level7
AREA = 4 * np.pi / (12 * 4**7) * (180 / np.pi * 3600) ** 2   # 区画の面積 [平方秒]
TAB = os.path.join(os.path.dirname(__file__), "..", "data", "dens_hp7.parquet")


def build(folder):
    d = pd.concat([pd.read_csv(f) for f in glob.glob(f"{folder}/*.csv")])
    d = d.dropna(subset=["gm"])
    d["gm"] = d.gm.astype(int).clip(2, 21)
    t = d.groupby(["hp7", "gm"]).n.sum().unstack(fill_value=0).sort_index(axis=1)
    cum = t.cumsum(axis=1)                       # cum[g] = G < g+1 の星数
    cum.columns = [f"lt{g+1}" for g in cum.columns]
    cum.reset_index().to_parquet(TAB)
    print("区画数", len(cum), "総星数", int(t.values.sum()))


def crowd_features(source_id, G):
    cum = pd.read_parquet(TAB).set_index("hp7")
    hp = (np.asarray(source_id, dtype=np.int64) // U)
    cols = np.array([int(c[2:]) for c in cum.columns])
    c = cum.reindex(hp).fillna(0).values
    lim = np.clip(np.floor(np.asarray(G, float) + 2).astype(int), cols.min(), cols.max())   # G < G*+2 の星
    idx = np.searchsorted(cols, lim)
    n_lim = c[np.arange(len(c)), idx]
    tot = c[:, -1]
    dens = tot / (AREA / 3600.0)                  # 個/平方分
    contam = n_lim / AREA * np.pi * 3.0 ** 2
    return pd.DataFrame({"crowd_dens": np.log10(dens + 1e-3), "crowd_contam": np.log10(contam + 1e-6)})


if __name__ == "__main__":
    build(sys.argv[1])
