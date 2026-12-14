# 宝くじ枠：Gaia DR4 で「想定外の天体」を探す（パイロット）

2026-12-14 / データ: Gaia DR4（gaiadr4.*）＋ AllWISE（IRSA）

## 結論（パイロット段階）

1. **「新種っぽい」と言える天体は、一次スクリーニングではまだ出ていない。** 上位候補の大半は、混雑域の混入・未分解の連星・Gaia 自身の推定（GSP-Phot）の失敗など、**同じ「ズレ方」をする集団**だった。同じパターンで何十個も並ぶものは、天体の個性ではなく系統誤差の可能性が高い。
2. **副産物のほうが本線に効きそう。** LSP 候補 28,313 星で、**LSP 振幅が大きいほど中間赤外超過（ダスト）が大きい**（順位相関 ρ = 0.45）。脈動振幅をそろえた5つの帯のどれでも正（ρ = 0.13〜0.44）。LSP 振幅 0.16 mag 超では 52% が超過あり、0.03 mag 未満では 0.6%。「LSP＝質量放出エンジン」と同じ向き。
3. **「LSPが強いのに赤外超過がない星」が 316 個ある**（LSP 振幅 > 0.1 mag のうち 9%）。質量放出エンジン説への反例候補、または「殻はあるがまだダストになっていない」段階の候補。上位30は `data/lsp_strong_no_irexcess.csv`。
4. **LSP 星は非 LSP 星より赤外超過が大きい。** 脈動周期と色をそろえた24区画のうち22区画で LSP 星の Ks−W3 が赤い。差の加重平均は +0.036 mag と小さいが、脈動周期が長い（> 160日）赤い星では +0.1〜+0.5 mag に広がる（`data/ir_lsp_vs_non.csv`）。
5. Gaia の RV が LSP 周期で振れている星は LSP 候補の 35%、対照（2周期あるが LSP 条件を満たさない星）では 27%。差は小さく、RV のサンプリングの癖でも説明できるので参考値。

## サンプル

| 名前 | 件数 | 選び方 |
|---|---|---|
| LPV | 104,731 | `vari_long_period_variable` のうち RV モデルあり（全件）。観測モード間の比較ができる星に絞った |
| 近傍星 | 93,697 | 視差 > 10 mas・視差/誤差 > 10・G < 19・BP/RP と RUWE あり・`unreliable_astrometry` でない星を random_index で約 37% 抽出 |
| LSP 候補 | 34,627 | LPV のうち、最長周期に本線と同じ Trabucchi+2023 Eq.10（A_G < 0.35 かつ A_G < 1e−7 P^2.5）、周期比 ≥ 3、最長周期 < 観測期間の 2/3 |

注意: 視差 > 10 mas だけで選ぶと、DR4 では G ≈ 21 の偽視差天体が 7 割を超える。品質条件は必須。

## 方法

- **特徴量**: 周期・振幅・光度曲線の形・色・位置天文の乱れ（RUWE など）・輝線割合・RV ばらつき。DR4 LPV の多周波モデル（`model_phot_frequency` は [f1, 2f1, f2, 2f2, …]）を分解し、主周期・LSP 周期・RV 周期を分けた（`scripts/lpvlib.py`）。
- **観測モード間の食い違い指標**: RV 周期 vs 測光周期、RV 振幅の期待値からのズレ、速度と光度の位相差、RVS 帯 vs RP 帯の変光幅、位置ノイズの期待値からのズレ、視差距離 vs GSP-Phot 距離、色 vs GSP-Phot 温度。
- **「似た星の中での異常」**: 各特徴量を、色×絶対等級（LPV は周期×絶対等級）の格子ごとに中央値・IQR で規格化してから Isolation Forest（500本×5シード平均）。これをしないと、明るい A 型星や白色矮星など「珍しいが正常な種族」が上位を占めた。
- **既知天体の除外**: Gaia DR4 の連星解（NSS）とは照合済み。SIMBAD・VSX は CDS が終日停止（404）していたため未照合。`known_rank` は全件 `unchecked`。CDS が戻ったら `scripts/crossmatch.py` を再実行する。
- **一次仕分け** (`scripts/screening.py`): 混雑域の混入疑い / 飽和 / 視差の誤り / 未分解の連星 / それ以外（promising）。

## 一次スクリーニングの結果

| リスト | 上位 | promising | 主な「ズレ方」 | 見立て |
|---|---|---|---|---|
| 近傍星 | 200 | 65 | [M/H]・色温度の食い違い・位置ノイズ (50件)、CMD外れ＋距離食い違い (12件) | 前者は暗い星での GSP-Phot の失敗が濃厚。後者は BP−RP ≈ 0、M_G ≈ 13〜15 で白色矮星（既知の可能性大） |
| LPV | 200 | 138 | RV 周期が測光周期よりずっと短い・RV 当てはめが悪い・G と RP が逆相関 | ほとんどが銀河面 \|b\| < 6°。RVS スペクトルへの隣の星の混入を疑う。光度曲線を見ないと判断できない |
| 妙な LSP | 100 | 50 | 赤外超過が極端に大きい・RV 振幅が 10〜180 km/s | 赤外超過は「LSP 振幅とともに増える」傾向の延長にいる星。RV 振幅 > 30 km/s は物理的に考えにくく、混入か測定の問題 |

図: `figs/near_overview.png`, `figs/lpv_overview.png`, `figs/lsp_odd_overview.png`、候補カード `figs/*_cards_*.png`（各候補でどの特徴量が何 IQR ずれたか）。

## 次の一手（おすすめ順）

1. **「LSPが強いのに赤外超過なし」316 星を本線に渡す。** 金属量（XGBoost）、光度、LSP 振幅で普通の LSP 星と比べる。本線の予測 (a)「低金属の LSP 星ほど赤外超過が小さい」と直接つながる。
2. CDS 復旧後に SIMBAD/VSX 照合を回し、既知を落とす。
3. promising 上位の光度曲線を見る（DR4 の epoch photometry は datalink が今日は応答せず。OGLE で引ける銀河中心方向の星から先に）。
4. 混雑・RVS 混入を特徴量の段階で落とす（近傍の明るい星の数を特徴量に入れる）。

## 再現

```bash
python anomaly/scripts/fetch_pilot.py lpv && python anomaly/scripts/fetch_pilot.py near   # Gaia TAP（60秒制限→自動分割）
python anomaly/scripts/features_iforest.py lpv && python anomaly/scripts/features_iforest.py near
python anomaly/scripts/crossmatch.py lpv && python anomaly/scripts/crossmatch.py near     # NSS + SIMBAD/VSX
python anomaly/scripts/lsp_odd.py                                                         # LSP 候補 × AllWISE
for n in lpv near lsp; do python anomaly/scripts/screening.py $n; done
python anomaly/scripts/plots.py lpv && python anomaly/scripts/plots.py near && python anomaly/scripts/plots_lsp.py
python anomaly/scripts/ir_lsp_vs_non.py                                                   # LSP vs 非LSP の赤外超過
```

生データ（parquet・全件スコア）はリポジトリに入れず、プロジェクト共有フォルダ `anomaly-data/` に置いた。
