# 独立監査（2026-12-18）

**判定: B — 相関は頑健、解釈には追加検証が必要**（初版 C → 追補 ⑥ で更新）。 詳細は [COMPLETE_AUDIT.md](COMPLETE_AUDIT.md)。

| 文書 | 中身 |
|---|---|
| [COMPLETE_AUDIT.md](COMPLETE_AUDIT.md) | 全体報告・判定・提案 |
| [STATISTICAL_REANALYSIS.md](STATISTICAL_REANALYSIS.md) | 独立再解析（再現、モデル比較、空間相関、collider、判定線、球状星団、H0/H1/H2） |
| [SYSTEMATIC_ERRORS.md](SYSTEMATIC_ERRORS.md) | 系統誤差（0〜0.10 dex 走査、温度、C/O、visit、XP と APOGEE の共通校正） |
| [THEORY_REVIEW.md](THEORY_REVIEW.md) | 伴星・ちり・Saio 型・TDC・サーモスタットの評価 |
| [CODE_AUDIT.md](CODE_AUDIT.md) | コードの問題点と修正案 |
| [REPRODUCIBILITY.md](REPRODUCIBILITY.md) | 再現手順（実行済み・未実行の区別つき） |
| [followup/FOLLOWUP_REPORT.md](followup/FOLLOWUP_REPORT.md) | 追加検証 3 本（星団内のクセ・周期比定義・温度をそろえた比較）。事前登録 [followup/PREREGISTRATION.md](followup/PREREGISTRATION.md)。判定は C のまま |
| [followup4/REPORT.md](followup4/REPORT.md) | SDSS-V DR19: 新規星で β = −0.82 ± 0.13、Payne でも同じ。合同で温度を入れても金属が残る。品質フラグの選び方に注意 |
| [followup3/REPORT.md](followup3/REPORT.md) | GALAH DR4 で再現: β = −0.27 ± 0.10（合格）。温度との縮退は残る |
| [mc/REPORT.md](mc/REPORT.md) | マゼラン雲との食い違い: 選び方・光度・振幅をそろえても SMC の LSP は予想より少ない（事前登録の判定「緊張」）。ただし数え方で SMC/LMC 比が 0.5〜2.7 まで動き、決め手にならない |
| [followup2/REPORT.md](followup2/REPORT.md) | 円盤の散開星団での同じ比較: 実行不能（LSP 星 1 星） |

- コード: `auditlib/`（プロジェクトのコードを import しない独立実装）、`scripts/a01〜a12`、テスト `tests/test_audit.py`（`python -m pytest -q audit/tests`）
- 結果: `results/`、図: `figures/audit_summary.png`

![summary](figures/audit_summary.png)
