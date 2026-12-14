# lsp-massloss

赤色巨星の長周期二次変光（LSP）を「質量放出のエンジン」として説明する理論の検証用リポジトリ。

## 本線の構成

| 段 | 内容 | 状態 |
|---|---|---|
| 1 | Gaia DR4 LPVカタログ×金属量の粗い集計（同光度でのLSP出現率の金属量依存） | 完了（[レポート](docs/stage1_report.md)） |
| 2 | OGLE-III 整数比超過の再現（旧スクリプト消失のため作り直し） | 未着手 |
| 3 | 選択関数込み階層ロジスティック回帰（注入回収テスト） | 未着手 |
| 4 | ガス殻3変数力学モデル | 第1版 `theory/`（結論と予測は theory/README.md） |
| 5 | 母集団合成 | 未着手 |

宝くじ枠（Gaia DR4 異常検知）は `anomaly/` に別系統で置く。

## 使い方

```bash
pip install -r requirements.txt
python scripts/00_discover_schema.py      # DR4のテーブル定義を results/schema/ に記録
python scripts/01_fetch_dr4_lpv.py        # 3 kpc 体積制限サンプル → data/（コミットしない）
python scripts/01b_fetch_xgboost_mh.py    # 検証用 [M/H]（APOGEE 学習 XGBoost）
python scripts/02_lsp_metallicity_tally.py --strict      # 主: GSP-Spec 品質フラグ厳格版
python scripts/02_lsp_metallicity_tally.py --mh xgboost  # 主な検証
python scripts/02_lsp_metallicity_tally.py               # 参考: フラグなし GSP-Spec
python scripts/02_lsp_metallicity_tally.py --mh gspphot  # 参考
python scripts/03_validate_mh.py                         # 金属量の信頼性比較
python -m pytest -q tests
```

Gaia アーカイブ（gea.esac.esa.int）への接続が必要。クラウド環境は「lsp-massloss」を使う。

## ドキュメント

- [docs/decision_log.md](docs/decision_log.md) 決定ログ
- [docs/observed_facts.md](docs/observed_facts.md) 観測事実一覧
- [docs/hypothesis_status.md](docs/hypothesis_status.md) 仮説状態表
- [docs/stage1_report.md](docs/stage1_report.md) 第1段レポート
- [docs/stage2_metal_report.md](docs/stage2_metal_report.md) 第2段 金属量効果の検証
