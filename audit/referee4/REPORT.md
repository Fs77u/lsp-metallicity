# 2次査読 指摘5（後半）への対応: SMC の奥行きと、2倍波比 A2/A1 の見かけのかさ上げ（2026-12-19）

事前登録: [PREREGISTRATION.md](PREREGISTRATION.md)（commit 330cfe0。Gaia のマゼラン雲表を開く前、注入計算の前に push）。
スクリプト: `a_depth_smear.py`（a）, `a_posthoc_harsher.py`（a の事後確認）, `b_harmonic_injection.py`（b）。結果: `results/`。

## 結論
| 検定 | 事前登録の判定 | 一言で |
|---|---|---|
| (a) SMC の奥行きで「RGB 先端すぐ下の OR=0.71」が作れるか | **再現せず（not reproduced）** | 奥行きぼかし（σ=0.2〜0.5 等）を LMC に足しても OR は 0.96〜0.99 にしか動かない |
| (b) 2倍波比の差 SMC−LMC は雑音（Ricean）と選び方で作れるか | **残る（survives）** | 同じ波形分布を両銀河に入れても差は +0.013 しか出ず、観測の +0.090 は 4.6σ 上 |
| (b) 2倍波の検出率の差（90% vs 80%） | **灰色** | 雑音だけで +0.036 は出る。観測 +0.107 との差は 2.7σ |

ただし (a)(b) とも「論文の書きぶりが正しい」と言い切れる結果ではない。
- (a) 奥行きは犯人ではないが、**小さい LSP の取りこぼし**なら 0.71 は作れる（事後確認、下記）。論文の「先端より下は SMC の検出が不完全」という但し書きは残すべき。
- (b) Ricean バイアスでは作れないが、差は**標本の選び方で大きく変わる**。カタログ振幅 0.02〜0.04 等の星だけでは差はゼロ（−0.002）、振幅で切らない完全標本では +0.036±0.016（2.2σ）。第6段（PR #32）の結論「6σ は大半が標本の切り方による」とは、原因の説明が変わる（雑音ではなく、0.04 等以上の星に差が集中している）が、「頑健な差ではない」という結論は同じ。

## 用語メモ（専門外の人向け）
- **奥行き（line-of-sight depth）**: SMC は視線方向に細長く、星ごとに距離が数 kpc ずれる。全部同じ距離と仮定すると、明るさ（絶対等級）が ±0.2〜0.5 等ほどぼやける。すると「RGB 先端のすぐ下」という帯に、本当は先端より明るい星（AGB 星）が混ざったり、帯の星が外へ出たりする。
- **オッズ比 OR**: 「LSP あり：なし」の比を SMC と LMC で割ったもの。1 なら同じ。0.71 は SMC の方が LSP が少ない側。
- **2倍波比 A2/A1**: LSP の明るさ変化を「基本の波（周期 P）」と「2倍の速さの波（周期 P/2）」に分けたときの振幅の比。0 なら完全な正弦波、大きいほど波形がいびつ。
- **Ricean バイアス**: 雑音があると、本当は振幅ゼロの波でも測ると必ず正の振幅が出る（振幅は「大きさ」なので負にならない）。A2 が小さい星や雑音の多い星ほど A2/A1 が大きめに出る。SMC の星は A1 が小さいので、このせいで SMC の A2/A1 が大きく見えている、というのが査読者の疑い。
- **注入回収テスト**: 本物の観測時刻と本物の雑音を使い、「答えが分かっている」人工の波を埋め込んで、同じ解析で測り直す。解析が答えをどれだけゆがめるかが分かる。

## (a) SMC の奥行き
### やったこと
LMC の星だけで「にせ SMC」を作った。LMC をランダムに半分に分け、片方（にせ SMC）の絶対等級に奥行きぶんのぼかし N(0, σ) を足す。
- D1: ぼかしだけ。
- D2: ぼかし＋SMC の距離（0.5 等遠い）ぶん暗くする。暗くなると小さい変光が検出できなくなるので、各周期の振幅を 10^(−0.2Δ) 倍して検出下限（LMC の元の明るさでの振幅の下位 5%）を割ったら消し、LSP 判定をやり直す。全部消えた星はカタログから落とす。
それぞれ 200 回くり返し、論文と同じ回帰（帯 −3.8<M_RP<−2.5、M_RP・観測回数・炭素星を補正）で「にせ SMC / 残りの LMC」の OR を出した。

### 結果（`results/a_summary.csv`）
| 奥行き σ（等） | D1: ぼかしだけ | D2: ぼかし＋距離・検出 |
|---|---|---|
| 0（確認用） | 1.00 | 1.02 |
| 0.2 | 0.98 | 0.97 |
| 0.3 | 0.96 | 0.96 |
| 0.4 | 0.98 | 0.97 |
| 0.5 | 0.99 | 0.98 |
| 観測 SMC/LMC | **0.71**（ln −0.34 ± 0.13） | |

（くり返しのばらつきは ln で ±0.05〜0.07）
- 事前登録の基準「すべての σ で OR ≥ 0.90 → 再現せず」を満たす。**奥行きでは 0.71 は作れない**。
- 理由: 先端のすぐ上（AGB 下部）と先端のすぐ下で LSP の割合がほぼ同じ（LMC で 58% 前後）なので、帯の境目で星が入れ替わっても割合はほとんど変わらない。
- 参考: 本物の SMC と、D2（σ=0.3）で劣化させた LMC 全体を比べると OR = 0.68。補正しても変わらない。

### 事後の確認（事前登録していない、`results/a_posthoc.csv`）
D2 の検出下限は甘すぎる可能性がある。実際、帯の星数 ÷ 先端より明るい星数は SMC 0.10、LMC 0.29、D2 のにせ SMC 0.31 で、本物の SMC は帯の星をずっと多く取りこぼしている。そこで検出下限を k 倍に上げてみた（σ=0.3）:

| 下限の倍率 k | 1 | 1.5 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| にせ SMC の OR | 0.96 | 0.88 | 0.77 | 0.59 | 0.46 |

下限を 2〜2.5 倍にすると 0.71 前後になる。つまり **「暗い星で小さい LSP を見落とす」効果なら 0.71 は十分に作れる**。ただし、この倍率でも星数の比（0.27）は本物の SMC（0.10）に合わないので、SMC カタログの先端より下の取りこぼしは、振幅の下限だけでは表せない別の要因（混み合い、カタログの選び方）も含んでいる。

### 論文への提案（付録 C, Gaia DR4 段落）
> "...and fewer just below the RGB tip (0.71). Line-of-sight depth does not explain this: adding a depth smear of σ = 0.2–0.5 mag to half of the LMC sample and comparing it with the other half gives odds ratios of 0.96–0.99 (pre-registered; with the SMC distance and photon-noise degradation of the amplitudes, 0.96–0.98). Incomplete detection of small LSPs can: raising the amplitude detection floor of the degraded LMC by a factor of 2–2.5 gives 0.7–0.8 (post hoc). The SMC catalogue below the tip is also much sparser relative to brighter stars (ratio 0.10 versus 0.29 in the LMC). We therefore do not use this band as evidence for or against a metallicity effect."

## (b) 2倍波比の注入回収
### やったこと
第6段の 5,585 星（OGLE-III I 等級、カタログの LSP 振幅 ≥ 0.02 等、SMC 1,207・LMC 4,378）の光度曲線を取り直し、各星で
「本物の観測時刻 + 本物の雑音（残差をずらして使う）+ 他の周期 + 答えの分かっている LSP の波」を作った。
波形の答え（R_true = A2/A1）は **両銀河で同じ分布**にした（＝本当は差がない世界）:
- N1: 全星 R_true = 0.30
- N2（主）: 2割の星は **2倍波なし（R_true=0）**、残り8割は LMC の高 S/N 星の R の分布から抜き出す
- N3（参考）: R_true が A1 とともに変わる（LMC で測った関係を両銀河に）
そして論文と同じ手順（カタログ振幅 ≥ 0.04 等で選ぶ → S/N・光度・周期の4分位で重みをそろえる → A2/A1 の重み付き中央値、2倍波の検出率 A2/σ ≥ 4）で測り直した。1 シナリオ 20 回。
カタログ振幅は、当てはめた波形の振れ幅の比で各星のカタログ値を伸び縮みさせて作った（2倍波が大きいとカタログ振幅も大きくなり、0.04 等の線を越えやすくなる＝査読者の言う選択の効果も入る）。

### 結果（`results/b_summary.csv`）
| | SMC 中央値 | LMC 中央値 | 差 D | 検出率 SMC / LMC | 差 H |
|---|---|---|---|---|---|
| **観測**（論文の選び方） | 0.433 | 0.343 | **+0.090 ± 0.016** | 0.92 / 0.81 | **+0.107 ± 0.025** |
| N1 差なしの世界（R=0.30） | 0.318 | 0.315 | +0.003 | 0.93 / 0.90 | +0.033 |
| **N2 差なしの世界（2倍波なし2割）** | 0.350 | 0.338 | **+0.013 ± 0.007** | 0.82 / 0.78 | **+0.036 ± 0.007** |
| N3（R が A1 で変わる） | 0.402 | 0.394 | +0.008 | 0.88 / 0.85 | +0.027 |
| 観測（完全標本: 当てはめ A1 ≥ 0.012、カタログ振幅で切らない） | 0.366 | 0.331 | +0.036 ± 0.016 | 0.80 / 0.79 | +0.018 ± 0.022 |
| N2（完全標本） | 0.320 | 0.322 | −0.002 | 0.77 / 0.75 | +0.017 |
| 観測（カタログ振幅 0.02〜0.04 等の星だけ、事後） | 0.218 | 0.220 | −0.002 | 0.47 / 0.40 | +0.073 |

- 中央値の差: 観測 − N2 = 0.077、誤差 0.017 で **4.6σ**、N2 は観測の半分未満。N1 でも 5.6σ。事前登録の基準で **「残る」**。Ricean バイアスと選び方を合わせても、差を作れるのは 0.013 まで（観測の約15%）。
- 検出率の差: 観測 − N2 = 0.070、**2.7σ → 灰色**。雑音だけで検出率の差の約3分の1（+0.036）は出る。SMC の星は S/N が少し高い（中央値 18 対 15）ためと考えられる。
- 論文の数字（0.386 / 0.291）と今回の観測値（0.433 / 0.343）が少し違うのは、周期をカタログ値で当てはめ直したこと（論文は P21 で測り直した周期）と、S/N の定義の違い。差の大きさ（+0.095 対 +0.090）はほぼ同じ。

### 読み方
- 査読者の懸念（Ricean バイアスと、2倍波の見えない星の扱い）は、**この差の主因ではない**。
- 一方、差は 0.04 等以上の星に集中していて、それ以下の星では消え、完全標本では 2.2σ に弱まる。第6段では log A1 を回帰に入れると +0.006±0.014 に消えた。**「SMC の LSP の方がいびつ」は選んだ標本によって 0〜0.09 と動き、頑健な性質とは言えない**。論文では探索的な補足にとどめるのがよい。

### 論文への提案（付録 C, Waveforms 段落の後半を置き換え）
> "...a harmonic is detected in 90% and 80% of LSP stars, respectively. An injection–recovery test on the real epochs and residuals, with identical harmonic-ratio distributions in both galaxies including 20% of stars without a harmonic, reproduces the full selection and weighting and yields differences of only +0.013 ± 0.007 in the median ratio and +0.036 ± 0.007 in the detection fraction (pre-registered), so noise (Ricean) bias and the treatment of undetected harmonics do not create the median difference and explain about a third of the difference in detection fraction. The difference is, however, confined to stars with catalogue LSP amplitudes above 0.04 mag: in a sample selected on the fitted first-harmonic amplitude it is +0.036 ± 0.016, and it vanishes when log A1 is included as a covariate (+0.006 ± 0.014). We regard it as exploratory."
（"we have not verified with injected light curves..." の一文は削除）

## 限界
- (a) D2 の検出下限は LMC カタログの振幅分布から作った粗いもので、光度曲線からの検出（Gaia DR4 個別測光は使えない）は真似ていない。事後確認のとおり、取りこぼしの強さ次第で OR は 0.5〜1.0 を動く。
- (b) 注入の母集団はカタログ振幅 ≥ 0.02 等の星なので、0.02 等未満から 2倍波で 0.04 等を越えてくる星は入っていない（その影響は R が大きい星ほど効くが、0.02→0.04 は振れ幅 2 倍が必要で、ほぼ無視できる）。周期はカタログ値で固定、2倍波の位相は LMC の分布から抜いた。
- (b) N2 の「2倍波なし2割」は仮定。N1（全星 0.30）と N3 でも結論は同じ。

## 再現
```bash
python audit/mc/m00_fetch_mc_parallel.py          # Gaia DR4 マゼラン雲 LPV（約 35 分）
python audit/referee4/a_depth_smear.py             # (a) 約 3 分
python audit/referee4/a_posthoc_harsher.py         # (a) 事後
# OGLE-III 光度曲線は ~/ogle3/lc に（results/stage6_harmonic/mc_stars_all.csv の id、OGLE サイトから 1 星ずつ、約 5 分）
python audit/referee4/b_harmonic_injection.py      # (b) 4 コアで約 2 分
```
