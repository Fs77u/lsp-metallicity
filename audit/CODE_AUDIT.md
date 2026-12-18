# CODE_AUDIT — Python コードの問題点と修正案

範囲: 主結果に効くコード（`lspml/`, `scripts/stage4_apogee/`, `scripts/stage4_disk_halo/03_analysis.py`, `scripts/stage4_indep/06_gc_recheck.py`,
`scripts/stage3_selection/05_analyze.py`, `paper/checks/*.py`, `tests/`）は行単位で読んだ。
その他の段（stage2〜6 の約 150 本、`theory/`）は grep による横断点検（例外処理・乱数・リッジ・選択の重複）にとどめた。**全ファイルの行単位監査ではない。**

## 総評

- **主結果を変える実装の誤り（バグ）は見つからなかった。** APOGEE β = −0.3592 ± 0.1145、XP β = −0.4410 ± 0.0158、球状星団 β = −1.04 は、独立に書いたコードで再現した。
- Gaia DR4 の生の Fourier 配列（共有の `lpv_rv.parquet`、104,816 星）から独立に LSP・楕円体判定をやり直すと、APOGEE 表と重なる 1,326 星で**判定は 100% 一致**。
  `model_phot_frequency` の並び (f1, 2f1, f2, 2f2, …) という仮定も、104,816 行中 104,812 行で成立（残る 4 行は f2 がたまたま 2f1 に一致する星で、位置で読むプロジェクトの方式のほうが正しい）。
- 問題は「誤り」より「**黙った処理**」と「**記録されない選択**」にある。下表の中・高は論文の数字の解釈に影響しうる。

## 指摘一覧

| # | 重さ | 場所 | 内容 | 主結果への影響（監査で測定） | 修正 |
|---|---|---|---|---|---|
| C1 | 中 | `scripts/stage4_apogee/02_build.py:47` | `AK_TARG` が NaN の 61 星は `M_Ks` が NaN → 回帰の `dropna` で**黙って除外**。事前登録にも論文にも無い選択 | β −0.359 → −0.333（A_K=0 で残すと）。3.14σ → 3.02σ | `audit/auditlib/sample.py::mks(ak_missing=...)` で明示。除外数をログに出す。テスト `test_mks_and_missing_extinction` |
| C2 | 中 | `scripts/stage4_apogee/01_fetch_lpv_upload.py:15` | APOGEE の **EDR3 の source_id をそのまま DR4 の source_id と結合**。DR4 で ID が変わった天体は黙って落ちる（`gaiadr4.dr3_neighbourhood` を使っていない） | **測定済み（追補）**: 主標本で ID が変わったのは 19 星（0.7%）。取り直した表で β = −0.359 ± 0.114、影響なし | `audit/scripts/a02_fetch_gaia.py`（neighbourhood 経由、probable_match → 最も近い一致）。実行済み |
| C3 | 中 | `scripts/stage4_indep/06_gc_recheck.py:64`, `paper/checks/referee_checks.py:104`, `scripts/stage2_massloss/04_gc_lsp.py:267`, `05_gc_feh_break.py:55`, `scripts/stage5_oc/02_analysis.py:101`, `scripts/stage5_visits/fit_visits.py:104` | ブートストラップで `LinAlgError` が出た回を `pass` で**捨て、件数を報告しない**。残った回だけの標準偏差は、特異にならなかった再標本に条件付けされている | 球状星団: 監査の再計算（疎なビンを統合）では失敗 0〜2/1000、SE 0.236（論文 0.229）で実質差なし | `audit/auditlib/logit.py::bootstrap` は失敗回数を返す。テスト `test_bootstrap_counts_failures` |
| C4 | 低 | `scripts/stage4_apogee/03_analysis.py:10-24`（同型が `stage4_indep/common.py`, `stage4_disk_halo/03_analysis.py`, `paper/checks/referee_checks.py`） | リッジ 1e−4（β にも掛かる）、反復 100 回で収束判定の結果を返さない、完全分離（全星 LSP / 全星非 LSP の光度ビン）を検出しない | β の偏り < 1e−4（`test_project_ridge_is_negligible_for_beta`）。ϖ/σ>10 などの部分標本では分離ビンが 1〜3 個あり、切片が発散しかけている（β への影響は小） | `fit_logit`: リッジ既定 0、収束・反復数・ヘッセ行列の条件数・分離ビンを返す。疎なビンは `lum_bins(min_count=…)` で統合 |
| C5 | 中 | `scripts/stage3_selection/05_analyze.py:111` 付近 | Horvitz–Thompson 補正後の割合を `np.clip(W/N, 1e-4, 0.999)` で切る。重みの上限（3.3/10）で結果が変わる。補完率の模型に [M/H] 自体を入れており、その係数がそのまま β に移る | 再実行していない（中間データ無し）。論文は補正値を「主張の根拠にしない」と書いており妥当 | 割合が 1 を超えるセルの数を報告。[M/H] 無しの補完率模型との差を主表に。**同じ補正を球状星団・バルジにも適用**（そこでは振幅と金属量の関係が逆なので、補正の向きも逆になるはず） |
| C6 | 低 | `lspml/criteria.py:18`, `scripts/stage4_apogee/02_build.py:31` | Eq. 9（楕円体）を「支配周期の G 振幅」と「RV の第 1 振幅」で判定。RV の周期が測光の周期と一致しているかは見ていない（FPR 論文では周期が一致する TQS で引いた線）。RV モデルの無い暗い星では楕円体を除けない | RV モデルのある星だけ: APOGEE −0.26±0.24、無い星 −0.34±0.13。XP は両方 −0.39。**楕円体の取り残しが効果を作っている兆候は無い** | 周期一致条件を追加し、RV モデルの有無を共変量として報告 |
| C7 | 低 | 品質カットのコピペ: `03_analysis.py::base`, `referee_checks.py`, `referee2/3/4_checks.py`, `stage4_disk_halo/03_analysis.py::apogee` | 同じ選択を 5 か所以上に手書き。将来ずれる危険 | 現時点では一致を確認 | 1 関数にまとめる（`audit/auditlib/sample.py::base_cuts`） |
| C8 | 低 | `paper/checks/referee2_checks.py:53`, `referee4_checks.py:58` vs `stage4_disk_halo/03_analysis.py:8` | K バンド減光係数が主解析 0.078、査読チェック 0.11 と不統一（コメントでは 0.114 を系統チェックとしている） | 小 | 定数を 1 か所に |
| C9 | 低 | `scripts/stage3_astrometry/04_fit_wobble.py:19,35`, `eplib.py:13`, `stage6_harmonic/02,07`, `stage5_mechanism/07,08` | `except Exception: pass/continue` で失敗した星を黙って除外 | 主結果には無関係（伴星否定 A3 の標本選択に影響しうる） | 失敗した星の一覧と数を出力 |
| C10 | 低 | `scripts/stage5_visits/` と論文 6 節 | 論文は「DR4 のエポック測光は使えなかった」と書くが、visit 検定は DR4 エポック G 測光を観測時刻に補間している | 記述の矛盾のみ | 論文の文言を「注入回収の時点では使えなかった」に直す |
| C11 | 中 | リポジトリ全体 | 主結果の入力（`/home/user/work/allstar_slim.parquet`, `rows/*.parquet`, `data/*.parquet`）が git にも DOI 付きの保管先にも無い。共有フォルダの中間表に依存 | 再現は「共有表がある限り」可能 | REPRODUCIBILITY.md の手順で、取得クエリ・日付・行数・ハッシュを記録。Zenodo に中間表を置く |
| C12 | 中 | `tests/` | テスト 3 ファイル（判定式・エミュレータ・合成データ）だけ。主結果の段（APOGEE 選択、オフセット走査、球状星団ブートストラップ、XP 標本の作り方）にテストが無い | − | `audit/tests/test_audit.py`（10 本）を追加。下記 |
| C13 | 情報 | 乱数 | 主要なブートストラップは seed 固定（7, 3 など）で再現可能。注入回収（`04_inject.py`）も seed あり | − | − |
| C14 | 情報 | データリーク | XP 金属量（XGBoost）は APOGEE で学習 → APOGEE と XP の「一致」は独立な確認ではない（統計上のリーク） | 解釈の問題（SYSTEMATIC_ERRORS.md 7） | 論文の「三つの独立な物差し」を「二つ（APOGEE 系と RVS）」に修正 |

## 修正版コード（`audit/auditlib/`）

| ファイル | 中身 |
|---|---|
| `logit.py` | `fit_logit`（Newton 法＋ステップ半減、リッジ既定 0、収束・反復・条件数を返す、重み付きならサンドイッチ共分散）、`robust_cov`（HC/クラスター頑健, CR1）、`lum_bins`（疎なビンの統合）、`separated_bins`（完全分離の検出）、`bootstrap`（失敗回数を返す） |
| `lspclass.py` | Eq. 9/10（原典で確認）、`split_fourier`（倍音を位置でなく周波数比で判定し、並びの仮定を検査）、`as_array`（文字列で保存された配列も読める） |
| `sample.py` | 論文 2〜4 節の APOGEE 選択を 1 関数に。A_K 欠損の扱いと視差ゼロ点を引数に |

## 追補で見つかった点

| # | 重要度 | 場所 | 内容 | 影響 |
|---|---|---|---|---|
| C15 | 低 | `scripts/stage4_apogee/*`（M_Ks の計算） | 減光に APOGEE の AK_TARG（H−[4.5] の色から推定）を使う。冷たい M 型巨星ほど過大（3D 地図との差 3200〜3500 K で +0.26 mag） | 地図の減光に替えても β = −0.34 ± 0.11（`audit/followup/f04_extinction_check.py`）。結論は変わらないが、色を使う解析（J−Ks）では誤る |
| C16 | 低 | 監査自身の `a02`（初版） | `dr3_neighbourhood` の列名を誤推定（`dr4_source_id`）。実行前の確認で判明し修正 | 監査初版は未実行だったので結果への影響なし |

## 追加テスト（`audit/tests/test_audit.py`, 10 本, `python -m pytest -q audit/tests` で全通過）

| テスト | 確かめること |
|---|---|
| `test_recovers_known_slope` | 既知の β を持つ合成データで β を回収 |
| `test_agrees_with_statsmodels` | 係数・SE が statsmodels GLM と 1e−6 で一致 |
| `test_cluster_cov_matches_statsmodels` | クラスター頑健 SE が statsmodels と一致 |
| `test_project_ridge_is_negligible_for_beta` | プロジェクトのリッジ 1e−4 の影響 < 1e−3 |
| `test_pure_bias_mimics_signal` | **物理効果ゼロでも LSP 星を 0.04 dex 低く読むだけで有意な β<0 が出る**（H2 の識別不能性）。補正すれば消える |
| `test_separated_bins_detected_and_merged` | 全星 LSP のビンを検出し、統合で解消 |
| `test_bootstrap_counts_failures` | 失敗回が数えられ、捨てられない |
| `test_eq10_and_eq9_match_fpr_paper` | 判定式が原典どおり（境界 P=300 d で 0.1559） |
| `test_split_fourier_order` | Fourier 配列の並びの検査 |
| `test_mks_and_missing_extinction` | 絶対等級と A_K 欠損の扱い |

既存テスト（`tests/`, `theory/tests/`）も監査環境で 23 本通過・1 本スキップを確認した。
