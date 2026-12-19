# 円盤の散開星団で APOGEE のクセを測る — 報告（2026-12-18 午後）

**結論: 実行不能。星が足りない。** 事前登録（[PREREGISTRATION.md](PREREGISTRATION.md), 0121828）の関門「LSP 星 5 星以上」を満たさなかった。
金属量が太陽に近い円盤の散開星団で、APOGEE の良質なスペクトルを持つ LSP 星は **全天で 1 星**（Tombaugh 2）だけだった。
σ = 0.015 dex に必要なのは 24〜114 星（団内の [Fe/H] のばらつきによる）なので、**1〜2 桁足りない**。判定 C は変わらない。

## 数字（`results/g01.json`）

| 段階 | 星数 |
|---|---|
| UCC の団員（1.83 万団） | 1,094,716 |
| うち APOGEE DR17 の良質な [Fe/H] を持つ | 3,849 |
| うち巨星（logg < 3.5） | 1,345 |
| うち Gaia DR4 の LPV 表にある（質を問わず） | 59 |
| うち score_lpv ≥ 3 | 4 |
| うち楕円体でなく、3200〜4500 K、基準星 3 星以上の円盤の団（[Fe/H]_ref > −0.5）にいる | 2（LSP 1、非 LSP 1） |

- 主（団員確率 ≥ 0.5、実在が確かな団 bad_oc = n）: **LPV 0 星**。
- 変種（bad_oc 込み）: 2 星。Tombaugh 2 の LSP 星は団の仲間より −0.19 dex、Berkeley 20 の非 LSP LPV は −0.11 dex。1 星ずつなので何も言えない。
- 必要な星数の見積もり N_LSP ≈ 2(s/0.015)²: 団内ばらつき s = 0.05〜0.11 dex → 24〜114 星。

## なぜ足りないのか
- 散開星団は若く質量の大きい星が多いので、LPV になる段階（赤色巨星の先端・AGB）の星がほとんどいない。
- APOGEE は散開星団の巨星を狙って観測しているが（OCCAM）、その多くは赤色巨星の手前の「赤い塊」の星で、LPV ではない。
- プロジェクト第5段 OC（docs/stage5_oc_report.md）でも、APOGEE を持つ散開星団の団員 LPV は 0 星だった（今回は UCC の団員を広げても 2 星）。

## 副（XP）について
事前登録の副 OB（XP 金属量での同じ比較）は再実施していない。第5段 OC で同じ形の測定が済んでおり（δ = +0.08 ± 0.11、31 星、大半が円盤の団）、
精度は目標の約 7 倍粗い。また XP の金属量は APOGEE で訓練されているので、APOGEE のクセの代わりにはならない。

## 意味
- 「LSP 星だけ APOGEE で 0.015〜0.04 dex 低く読まれる」可能性を、円盤の金属量域で直接確かめる手段は、**今ある公開データ（APOGEE DR17 × Gaia DR4 × 散開星団）には無い**。
- 球状星団（金属が少ない側）では、追補の検定 1 でクセの証拠は出なかった（最良 −0.009 ± 0.018）。それを円盤に外挿してよいかは、データで確かめられない。
- 残る道は、別の測り方（例: SDSS-V/Milky Way Mapper の多数回観測の巨星、GALAH DR4 の別解析との比較、広い連星の大規模分光）で、APOGEE の LSP 星の読み違いを間接的に測ること。

## 再現
```bash
git clone --depth 1 --filter=blob:none --sparse https://github.com/ucc23/UCC ucc && (cd ucc && git sparse-checkout set assets)
python audit/followup2/g01_open_clusters.py ucc/assets $W/data/apogee_slim.parquet g01.json $W/data/build_fresh.parquet
```
事前登録からの変更: DR4 LPV の照合は `dr3_neighbourhood` 経由のアップロード照会が Gaia archive で毎回タイムアウト（408）したため、
監査の取り直し表（a02/a03、dr3_neighbourhood 経由）にある 298 星はそれを使い、残る 1,047 星は DR4 LPV 表を ID で直接引いた
（主標本で ID が変わるのは 0.7%）。結論（星が足りない）には影響しない。
