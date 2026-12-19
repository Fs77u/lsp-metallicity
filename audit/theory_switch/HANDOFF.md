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

## 宿題(優先順)
1. **APOGEEで確認(事前登録の確認用データ)**: まだ誰もこの量を計算していない本物の検証データ。
   `python code/switch_test.py <repo>/audit --apogee build_fresh.parquet results` → results_apogee.json。
   判定は PREREG.md 4節の最後(APOGEE単独で S−W>0 を2σ以上、かつ W<0 を2σ以上なら確認)。しきい値関数 t(A_puls) は
   APOGEEだけで作り直される(PREREGは「調べるサーベイを合わせて」なので、単独実行ではそのサーベイ内で作る、と読む)。
   build_fresh.parquet に model_phot_frequency / model_g_amplitude 列があること、base_cuts が FE_H→FE を作ることを確認。
2. **場の星と球状星団の逆転**: 場では低金属ほど脈動が強い、星団では高金属ほど強い。年齢代用([O/Fe])では説明できず。
   Gaia G帯の振幅はTiO吸収と温度に左右されるので、まず帯域の影響を外す(K帯やASAS-SN Vの振幅、あるいは温度を固定)。
   ここに本当の差が残れば、LSPより大きな話(場の巨星の脈動の金属量依存)になりうる。次も先に予想を書いて固定してから。
3. Gaia LPVカタログに入る条件(振幅で決まる)を模擬して、揺れ幅と金属量の傾きがそれで作れないか確かめる(未着手、査読で最重要)。
4. 物理の筋: 振動型対流モード(Saio+2015、外側の非断熱層=不透明度に敏感)と、ちりの雲を伴う伴星(Soszynski+2021)。
   2612.07955 と 2604.09767 は伴星説に否定的。今回の結果(揺れ幅がどの脈動域でも低金属で大きい)はどちらとも矛盾しない。

## 注意
- t_common.beta は多くのフィットで converged:false を返すが、版4と同じ値が出る(厳しい収束判定とまばらな明るさ区分のせい)。
- PREREG本文の「書いた時刻」は見積もりで、凍結記録の時刻が正。
- 探索的(explore_*)は事前登録外。論文に使うなら「探索的」と明記。
最終更新: 下の行を参照
最終更新: 04:08 UTC
