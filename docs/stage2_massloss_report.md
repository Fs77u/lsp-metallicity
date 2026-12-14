# 第2段「質量放出との結びつき」（アイデア④⑥）

## 結論（2026-12-14 時点）

- **⑥ 球状星団での直接テスト：「質量放出が多いほどLSPが多い」は支持されない。**
  本線と同じ品質カット（score_lpv≥3, M_RP<−2）で、Tailo+2020 の RGB 質量放出 μ1G が大きい団ほど
  LSP 率はむしろ低い（β=−0.80 per 0.1 M☉、星団ブートストラップ 2.2σ、170星37団）。
  LSP 率は [Fe/H] が低いほど高い（−1.5/dex, 3σ）。銀河系フィールドの結果（本線第1段 β=−0.57/dex）と同じ向き。
  フィールドでは低金属ほど RGB 質量放出も多い（Li 2025, arXiv:2505.12794）ので両者が揃って見えるが、
  球状星団では μ1G が金属量とともに増える（Tailo+2020）ため両者が逆に動き、切り分けられる。
  ⇒ LSP は「質量放出の量」ではなく「低金属」に付いてくる。
- **理論スレッドの予測「[M/H]<−1.5 で LSP 急減」は球状星団では出ない。**
  [Fe/H] −2.5〜−2.0 で 82%（9/11）、−2.0〜−1.75 で 74%、−1.75〜−1.5 で 70%、−1.5〜−1.0 で約57%。
  折れ線ロジスティック（結び目 −1.5、光度・振幅補正）の金属不足側の追加傾きは −1.3±1.1（急減なら正）。

## 注意（弱点）

- score_lpv=1 の団員（73%）は LSP 率 3.5%、score≥2 は約60%。score 1 を混ぜると μ1G 係数の符号が反転する
  （+0.79, 3.3σ）。本線と揃えた score≥3 を主結果とするが、選択関数（注入回収）なしでは確定できない。
- 振幅（a_dom）を説明変数に入れた全101団では [Fe/H] 係数 −0.3±0.3 と弱まる。ただし a_dom は LSP 自身の振幅を
  含む場合があり、補正として過剰の可能性（脈動振幅だけで入れ直すのが次の作業）。
- 金属欠乏団の LSP 周期は 280〜340 日に 43% が集中。低光度で D 系列が短いのは自然だが、Gaia の観測パターン由来の
  偽周期でないかは未確認。
- 球状星団の星は ~0.8 M☉・12 Gyr、多世代（ヘリウム差）を含む。μ1G は HB 形態からのモデル依存の値。

## ④ WISE 中間赤外超過

- 宝くじ枠スレッドが「LSP 振幅が大きいほど Ks−W3 超過が大きい（ρ=0.45）」を確認済み（PR #3）。
  本段は重複を避けて **赤外超過の金属量依存（XGBoost 金属量）** と LSP×[M/H] の交互作用に集中する。
- スクリプト: `scripts/stage2_massloss/01_fetch_lpv_wise.py`（Gaia 側）→ `01b_fetch_allwise_irsa.py`（IRSA で位置照合）
  → `03_ir_excess.py`。結果は追って追記。

## 使い方

```bash
python scripts/stage2_massloss/02_fetch_gc_lpv.py      # 170団の周りの DR4 LPV
python scripts/stage2_massloss/04_gc_lsp.py            # 団員判定・団ごとの LSP 率・ロジスティック
python scripts/stage2_massloss/04_gc_lsp.py --robust   # 星団ブートストラップ・LOO・品質カット
python scripts/stage2_massloss/05_gc_feh_break.py      # [Fe/H]=-1.5 の折れ曲がりテスト
```

外部データ（`data/ext/`、コミット済み）:
- `vasiliev_baumgardt2021_gc.txt`: GaiaTools/result.txt（Vasiliev & Baumgardt 2021）中心・距離・平均固有運動
- `harris2010_mwgc.dat`: Harris (1996, 2010 版) [Fe/H], E(B−V)
- `tailo2020_table2_mu1g.csv`: Tailo+2020 (arXiv:2009.01080) Table 2 の M_tip,1G と μ1G（44団、arXiv HTML から抽出）
