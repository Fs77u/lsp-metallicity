# 事前登録: 残る穴の点検（2026-12-18 23:58 UTC、下の量はまだ計算していない）

## Q1: 「LSP 星の揺れが分光の読みを狂わせる」クセが効果を作っているなら、静かな LSP 星では効果が弱まるはず（3 サーベイで）
- 標本: APOGEE DR17 主標本（2,724）、GALAH DR4（1,399）、SDSS-V DR19 新規星（事前登録版 2,933）。
- 静かな LSP 星 = LSP 星のうち支配周期の G 振幅が各サーベイの LSP 星の下位 1/3。比較対象は全非 LSP 星。論文と同じモデルで β_quiet。
- 判定（3 サーベイの逆分散加重平均で）: **クセ説を支持しない** = β_quiet が負で 2σ 以上、かつ全 LSP の β と 2σ 以内で一致 /
  **クセ説を支持** = β_quiet が全 LSP の β より 2σ 以上ゼロ寄り / それ以外は灰色。
- 付帯: 上位 1/3（揺れの大きい LSP 星）の β_loud。

## Q2: 品質カット・温度範囲の選び方への敏感さ（DR17 と GALAH）
- DR17: Teff 範囲を 3000〜4700 K に広げる、S/N ≥ 50 に緩める。GALAH: flag_sp を外す（flag_fe_h は残す）、Teff 範囲を広げる。
- 判定はしない（記述）。β の幅を論文の系統誤差として書く。DR19 では同じ点検を済ませた（followup4）。

## Q3: 論文の看板の数字の決め方（ここで決めておく）
- 看板は「3 つの独立な分光サーベイの β の逆分散加重平均」とし、DR19 は**品質フラグを外した控えめ版**（−0.55 ± 0.11, 新規星）を使う。
  事前登録版（−0.82）は本文に併記する。DR17 は論文の事前登録値 −0.36 ± 0.12、GALAH は −0.27 ± 0.10。

---
## Addendum (written after Q1–Q3 results, before any Q4/Q5 number was computed)

### Q4. Sensitivity to the LSP boundary in three surveys (descriptive + one rule)
Scale the amplitude limit of Eq. 10 (1e-7 P^2.5) by f ∈ {0.3, 0.5, 0.7, 1.0, 1.5, 2.0}, reclassify the dominant period,
and refit β in APOGEE DR17, GALAH DR4 and DR19 new stars (no-flag version, the one used for the headline).
Rule: if the inverse-variance combination stays β<0 at ≥2σ for f=0.5, the APOGEE-only loss at f=0.5 found in the
first audit is called "small-sample fragility"; otherwise "boundary-driven".

### Q5. Catalogue-entry (collider) check
Restrict to stars that would be in the LPV catalogue without their LSP: the largest-amplitude fundamental period
that fails Eq. 10 (the pulsation period) has G semi-amplitude ≥ A_min (main 0.03 mag; 0.02 and 0.05 as variants).
LSP present = another published fundamental period with P/P_puls in [4, 15]. Fit logit with M_Ks bins + [Fe/H]
in each survey and combine by inverse variance (main), and with log A_puls as extra covariate (variant).
Rule: combined β<0 at ≥2σ → "collider through catalogue entry does not create the effect";
|β|<1σ → "effect not seen once entry is independent of the LSP"; otherwise gray.
Known limitation stated in advance: detection of the secondary LSP still depends on its amplitude, so this does not
separate incidence from amplitude; it only removes the catalogue-entry route.
