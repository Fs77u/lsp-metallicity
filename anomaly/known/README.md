# 宝くじ枠 第2回：既知天体の除外と一次スクリーニング（2026-12-15）

## 結論

1. **新種候補はまだ出ていない。** 光度曲線や色・明るさで確かめられた候補はすべて「よく知られた種類の星」か「測定の雑音」だった。
2. **SIMBAD・VSX 照合は今日もできなかった。** CDS（SIMBAD/VizieR）は今日も全面停止（外部からも 404）、VSX（AAVSO）はこの環境の通信許可外。代わりに Gaia アーカイブ内の表だけで「既にカタログに載っているか」を調べた（`scripts/known_gaia.py`）。研究済みかどうか（文献数）は分からないので、あくまで代用。
3. **混雑度を入れたら LPV 上位の「混雑域の混入」偏りが消えた。** 全天の星密度（HEALPix 19.7万区画×等級別、約20億星）を Gaia DR4 から集計し、混雑度の近い星どうしで比べるようにした。LPV 上位200のうち「混雑度上位20%の場所」にいる星は 58% → 20%（偶然並み）。近傍星は 32% → 30% でほぼ変わらず（近傍の上位はもともと混雑が原因ではない）。
4. **残った上位の正体**
   - LPV：典型的な**ミラ型**（振幅 2.5〜3.3 等）が並ぶ。ミラ型は速度の変化が正弦波でないので「RV の当てはめが悪い」で浮く。もう一群は**ほとんど変光していない星**（0.02 等）で、特徴量が雑音に振り回されている。
   - 近傍星：42 星中 37 星が**白色矮星**。Gaia の温度・金属量の推定（GSP-Phot）は普通の星向けで、白色矮星では外れる。その「外れ」を異常と判定していた。

## 数字

| リスト | 上位 | 既にカタログ有り（明るい星/変光星） | 一次仕分けで promising かつカタログ無し |
|---|---|---|---|
| LPV（混雑度込み） | 200 | 118（31 / 87） | 60 → 光度曲線を見た11星は全部ハズレ、49星は未判定 |
| 近傍（混雑度込み） | 200 | 36（6 / 30） | 42 → 40ハズレ、2保留 |

保留2星（近傍）:
- rank 185（Gaia DR4 6745847919120817152）: 視差どおりなら同じ色の矮星より約7等明るい赤い星。RUWE 2・像の乱れ大で、**隣の星との重なりで視差が狂った遠方の巨星**の可能性が高い。
- rank 182（6686812150531130112）: 白色矮星の列と主系列の間。白色矮星＋M型星の連星や激変星の可能性。

全候補の判定は `remaining_verdict.csv`、光度曲線は `../figs/lc_lpv_crowd_1.png`。

## 次の一手

1. 特徴量の直し: ミラ型（振幅 > 1 等）は RV 当てはめの良さを特徴量から外す／振幅が雑音並みの星は LPV リストから外す。これで上位がまた入れ替わる。
2. Gaia の光度曲線サーバ（datalink）が戻ったら残り49星を取得（`scripts/epoch_phot.py` は途中から再開可）。
3. CDS が戻ったら `scripts/crossmatch.py lpv_crowd` / `near_crowd` を再実行して文献数で既知を落とす。

## 再現

```bash
python anomaly/scripts/fetch_density.py /tmp/dens && python anomaly/scripts/crowding.py /tmp/dens   # 全天星密度（約10分）
python anomaly/scripts/features_iforest.py lpv crowd && python anomaly/scripts/features_iforest.py near crowd
for n in lpv_crowd near_crowd; do python anomaly/scripts/crossmatch.py $n; python anomaly/scripts/screening.py $n; python anomaly/scripts/known_gaia.py $n; done
NW=2 python anomaly/scripts/epoch_phot.py anomaly/known/remaining.csv /tmp/ep
python anomaly/scripts/plots_lc.py anomaly/known/remaining.csv /tmp/ep
```
入力の parquet はプロジェクト共有フォルダ `anomaly-data/`（`dens_hp7.parquet`、`*_crowd_scored.csv.gz` も置いた）。
