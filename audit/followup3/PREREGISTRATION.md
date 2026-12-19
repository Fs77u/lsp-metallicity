# 事前登録: GALAH DR4 の金属量で LSP 効果を測り直す（2026-12-18 21:10 UTC、GALAH の巨星表を取る前）

ねらい: 論文の看板 APOGEE β = −0.36 ± 0.12 が、別の分光サーベイ（GALAH DR4: 光学、別の解析コード、南天）でも出るか。
APOGEE（近赤外 H バンド、ASPCAP）と GALAH（光学 4 バンド、The Cannon/ニューラル網による全スペクトル当てはめ）では、
LPV の大気の揺れが金属量の読みに与える影響が違うはず。両方で同じ向き・同じ大きさなら「APOGEE 固有のクセ」説は弱まる。
ただし「LSP 星の大気が両方の解析を同じ向きに狂わせる」可能性は残る（共通のクセは区別できない）。

## データ
- GALAH DR4 `galah_dr4.mainstartable`（Data Central TAP）: logg < 2、3200 ≤ teff ≤ 4500、flag_sp = 0、flag_fe_h = 0、snr_px_ccd3 ≥ 30、
  炭素星除外（c_fe − o_fe > 0.2、どちらか無ければ除外しない）。同じ gaiadr3_source_id は snr_px_ccd3 最大を残す。
- Gaia DR4 LPV（score_lpv ≥ 3）。EDR3/DR3 → DR4 は `dr3_neighbourhood`（Gaia archive が詰まる場合は DR4 LPV 表を ID で直接引き、その旨を書く）。
  LSP 定義は論文と同じ（支配周期が Eq. 10）。楕円体（Eq. 9）除外。マゼラン雲（LMC 12°, SMC 7°）除外。
- 光度: M_Ks = ks_m − a_ks（GALAH の値、負は 0）+ 5 log10(parallax/100)、parallax は GALAH 表の Gaia DR3 値。parallax/error > 5、M_Ks < −4.5。

## 検定
- 主 G1: 論文と同じモデル（M_Ks 0.25 等ビン、−9 から）+ fe_h。
  **合格** β < 0 かつ 2σ 以上 / **灰色** β < 0 で 2σ 未満 / **不合格** β ≥ 0。あわせて APOGEE の −0.36 との差を σ で書く。
  （独立な再現なので基準は 2σ。星数が 300 未満なら「検出力不足」と明記。）
- 副 G2: APOGEE にも入っている星を除いた GALAH だけの星で G1。
- 副 G3（両方のサーベイにある星）: Δ = [Fe/H]_APOGEE − [Fe/H]_GALAH を LSP 星と非 LSP LPV で比べる（差 = 二つの解析のクセの違い）。
  M_Ks ビン内で比べる回帰 Δ ~ ビン + LSP、ブートストラップ 2000 回。|差| が 0.015 dex より有意に大きければ、少なくとも一方に LSP 固有のクセがある。
- 副 G4: G1 に Teff を加える。LSP − 非 LSP の金属量差 D（同光度）と、LSP 星だけ fe_h をずらしたとき 2σ が消えるずれ幅。
