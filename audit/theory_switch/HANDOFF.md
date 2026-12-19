# 引き継ぎメモ: LSP「脈動の強さで切り替わる説」の事前登録検定(天文チャンネルへ)

更新: 2026-12-19(作業スレッドは「トークンの消費」チャンネル。版4のファイル・ブランチには一切書き込んでいない)

## 場所
- 共有フォルダ: /mnt/project-files/lsp-theory/
  - PREREG.md(説1: 脈動で切り替わる)、PREREG2.md(説2: 年齢・質量)、凍結記録 PREREG_FREEZE.txt / PREREG2_FREEZE.txt
  - RESULTS.md(英語、数値の全部)、REPORT_ja.md(Fさん向けのやさしい説明)、fig_switch.png
  - code/: switch_test.py(本検定、APOGEE用の入口つき)、age_test.py、explore_decomp.py・explore_masking.py(探索的と明記)、
    fetch_galah_lpv.py、make_fig.py
  - inputs/: 天文ライブラリ audit/samples/ からのコピー(h03_sample、dr19_new_noflag_with_aspcap、lpv_cache_v10、
    s7_v10_new_sample)と、Gaia DR4 から取り直した GALAH の LPV 行 galah_lpv.parquet
  - results/: results_main.json、results_age.json、explore_decomp.json、explore_masking.json
- リポジトリ: Fs77u/lsp-metallicity、ブランチ **claude/lsp-theory-prereg**(claude/lsp-v4-referee5 から分岐)。
  audit/theory_switch/ に上と同じもの。PREREG は計算前にpush: bcc21b3(04:03:03 UTC)、PREREG2: 8b8ac7f(04:05:21 UTC)。
- 実行: `python code/switch_test.py <repo>/audit inputs results`(数秒)。repo の audit/referee5/t_common.py と auditlib を使う。

## 結論(短く)
1. 説1(LSPの金属量依存が強い脈動で消える): **支持されない**。判定は事前に決めた「見落とし(マスキング)で説明できる」。
   LSPの揺れ幅そのものは、脈動が弱い星でも強い星でもLSPだけの星でも、金属が少ないほど大きい(合同 −0.135 ± 0.015 dex/dex、
   強い側 −0.086 ± 0.029)。強い側で弱く見える分は、強い脈動に小さいLSPが埋もれる効果のシミュレーションと一致(差0.6σ)。
2. 版4の「脈動が強い星では金属量の効果が消える」は、強い星ではふつうの脈動の揺れ幅も金属が少ないほど大きくなり
   (DR19 −0.26 dex/dex)、LSPと差し引きゼロになるため(探索的分解、4つのセルすべてで符号一致)。
3. 「低金属の星は脈動が弱いのでLSPが勝ちやすいだけ」(見かけの効果D)は、場の星では逆向き(−11.5σ)で、主因ではない。
   → 版4の査読対応に使える: 金属量の効果はLSPの揺れ幅そのものにある。
4. 説2(場の星の金属量効果は年齢・質量のせい、[O/Fe]で代用): **判定不能**、むしろ逆向きの兆候。支持なし。
5. GALAHとDR19で強い側の結果が違う(GALAHは切り替えっぽい、DR19は全く無い)。DR19フラグありは逆向き。

## 追加の結果(04:20以降)
6. APOGEE確認(事前登録の確認用データ): 済み。天文ライブラリの stage4_apogee/stage4_apogee_stars.parquet(手順2'の表)から
   論文と同じ2,723星を復元(β=−0.359±0.115、論文と一致)。判定は同じく「見落としで説明できる」、確認条件(S−W>0を2σ)は満たさず。
   `code/build_apogee.py` → `inputs/apogee_build.parquet` → `switch_test.py --apogee`。results/results_apogee.json。
7. GALAHとDR19の食い違い(PREREG3、d22b9e4): 原因は **GALAHの[Fe/H]のばらつき**(Gaia XPとの差の散らばり 0.34 dex、
   3500K未満で0.94 dex。公称誤差は0.06)。XPにそろえると差は3.5σ→1.3σ(判定 EXPLAINS)。構成の違い・範囲・偶然は説明せず。
   探索的: XPの目盛りでは3サーベイの傾きがそろい(強い側 p=0.11、弱い側 p=0.63)、強い側と弱い側も同じ(−0.180 と −0.176)。
   → 版4への示唆: GALAHの調査値での傾きは薄まっている。v4 T1のGALAH 3500K以下(+0.13)もこれで説明できる可能性。
   results/results_discrepancy.json、fig_common_scale.png。

## サイクル1〜7の結果(PREREG4〜11、すべて計算前にpush済み、詳細は RESULTS.md)
- 合格ライン: これまでの全検定数でボンフェローニ補正(7周目で48本、|z|≥3.28)+2サーベイ以上で再現。
- 合格(発見候補): ①LSP振幅・LSP/脈動の振幅比・K−W3(12µm超過)は低金属ほど大きい — 速度で選んだ古い星でも(6周目)、
  速度を固定しても(PREREG11)3サーベイすべて。②K−W3の金属量依存は12µmだけ、低振幅の星では消える(3周目)。
  ③LSPの視線速度振幅も低金属ほど大きい(1周目H6)。
- 不合格・不確定: 周期と周期比(APOGEEのみ)、光度曲線の形(Gaiaの配列は常に2f項を持つので検定不能)、
  振幅との交互作用(−2.2σ)、astroNN年齢(この星々では不自然な相関、信頼できない)。
- 方法の選び直し: 4・5周目(|Z|)の混み具合の懸念を見て6周目で速度に切り替えた。全検定を本数に数えている。
- 版4への示唆: 選択効果(混み・距離・読み取り)では説明できない、という査読対応の材料。12µm超過の逆向きは新しい主張になりうるが、
  W3帯の光球の寄与を外す確認が要る。コード: code/h4_test.py, k5_test.py, n6_test.py, z7_test.py, d8_test.py, v9_test.py, c7_test.py。

## サイクル8〜12(PREREG12〜16、詳細は RESULTS.md)
- 発見候補「銀河系の酸素の多い長周期変光星では、中間赤外(12・22µm)の超過が低金属ほど大きい」は、M_K・T_eff・減光・周期・振幅・
  運動学を固定しても、炭素星除外・新しい星(約4,300)・広がった星を除いても、3サーベイで残る(12周目で累積63検定、|z|≥3.36)。
- 速度だけの検定(R1)でも勾配あり(2サーベイ)、IV/O=0.63 [0.37, 0.90] → 読み取り由来は最大6割ほどの可能性。
- 鉄のちり説(McDonald+2011)は不支持(低金属ほどケイ酸塩帯が相対的に強い)。先行研究は要旨レベルで確認、同じ向きの報告は見つからず。
- データの訂正: DR19のK等級の番兵値1星、9周目C3の速度の上限漏れ(結論不変)。
- 次にやるとよいこと: 本文レベルの文献確認(McDonald+2012/2017 Tycho-Gaia、Origlia+2014、Sloan+2010)、W4だけ(光球の影響が小さい)での
  全検定の再確認、lsp-entryの参入補正後の再計算、SEDフィットでのちりの量(質量放出率)への換算。コード: o12_test.py, c13_test.py, r14_test.py, s15_test.py, q16_test.py。

## サイクル13〜16(PREREG17〜20)
- 13: 最も揺れの小さい3分の1ではK−W4の傾き +0.006±0.032(ゼロ)、最も大きい3分の1では −0.69。視差の精度が高い星だけ、|Z|<0.3kpcだけでも残る。
- 14: R_galを道具にする検定は、第1段階(外側ほど低金属)が逆向きで検定不能(本数には数えた)。
- 15: APOGEE系でない金属量: RVS厳格(149星)で −3.3σ(XPと同じ傾き)、GALAH調査値で −3.2σ(傾きはXPの約0.2倍)→ 合格ライン未満で「発見」を取り下げ。
  注: XP(Andrae+2023)はAPOGEEのラベルで学習 → APOGEE系の振幅依存の測り癖(lsp-gcの報告)を共有しうる。
- 16: RVS(フラグなし)を道具にした2SLS: K−W4 −0.69±0.06、log A_LSP −0.215±0.022、log A_puls −0.222±0.028、XPとの比 0.9〜1.1、
  3サーベイすべて有意 → APOGEE系だけの癖ではない。残る弱点はRVSも同じ向きに癖を持つ可能性と、LPVカタログ参入。累積75検定、|z|≥3.41。
- コード: t17_test.py, g18_test.py, u19_test.py, v20_test.py、fetch_gspspec.py(Gaia DR4 ap_rvs)。

## 宿題(優先順)
1. **(済み)APOGEEで確認(事前登録の確認用データ)**: まだ誰もこの量を計算していない本物の検証データ。
   `python code/switch_test.py <repo>/audit --apogee build_fresh.parquet results` → results_apogee.json。
   判定は PREREG.md 4節の最後(APOGEE単独で S−W>0 を2σ以上、かつ W<0 を2σ以上なら確認)。しきい値関数 t(A_puls) は
   APOGEEだけで作り直される(PREREGは「調べるサーベイを合わせて」なので、単独実行ではそのサーベイ内で作る、と読む)。
   build_fresh.parquet に model_phot_frequency / model_g_amplitude 列があること、base_cuts が FE_H→FE を作ることを確認。
2. **場の星と球状星団の逆転**(lsp-gc スレッドへ移管。APOGEEには astroNN の年齢 nn_age_lowess_correct があり、[O/Fe]より良い年齢の代わりになる): 場では低金属ほど脈動が強い、星団では高金属ほど強い。年齢代用([O/Fe])では説明できず。
   Gaia G帯の振幅はTiO吸収と温度に左右されるので、まず帯域の影響を外す(K帯やASAS-SN Vの振幅、あるいは温度を固定)。
   ここに本当の差が残れば、LSPより大きな話(場の巨星の脈動の金属量依存)になりうる。次も先に予想を書いて固定してから。
3. (lsp-entry スレッドへ移管)Gaia LPVカタログに入る条件(振幅で決まる)を模擬して、揺れ幅と金属量の傾きがそれで作れないか確かめる(未着手、査読で最重要)。
4. 物理の筋: 振動型対流モード(Saio+2015、外側の非断熱層=不透明度に敏感)と、ちりの雲を伴う伴星(Soszynski+2021)。
   2612.07955 と 2604.09767 は伴星説に否定的。今回の結果(揺れ幅がどの脈動域でも低金属で大きい)はどちらとも矛盾しない。

## 注意
- t_common.beta は多くのフィットで converged:false を返すが、版4と同じ値が出る(厳しい収束判定とまばらな明るさ区分のせい)。
- PREREG本文の「書いた時刻」は見積もりで、凍結記録の時刻が正。
- 探索的(explore_*)は事前登録外。論文に使うなら「探索的」と明記。
旧更新: 下の行を参照
旧更新: 04:08 UTC

旧更新2: 04:25 UTC
旧更新3: 04:44 UTC
旧更新4: 05:07 UTC
最終更新: 05:12 UTC
