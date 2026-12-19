# 引き継ぎメモ: LSP論文 版4(天文チャンネルへ)

更新: 2026-12-19(このファイルは16:00 JSTまで更新される。最後の更新時刻は末尾)

## 場所
- リポジトリ: Fs77u/lsp-metallicity、ブランチ **claude/lsp-v4-referee5**(claude/project-thread-24y7x1 から分岐。mainには未マージ、既存ブランチは書き換えていない)
- 本文: `paper/main.tex`(TODO-○○ の印が残っている所がAPOGEE待ちの数字。`paper/v4/fill_todo.py` で値を差し込んでからビルド)
  - 差し込み値: 暫定版 `paper/v4/todo_pending.json`(APOGEE待ちの所は "pending" になる)
  - ビルド: aa.cls と linenoaa.sty は天文ライブラリの arxiv_submission/lsp_metallicity_arxiv_v2.tar.gz から取り出す。`python paper/v4/fill_todo.py paper/v4/todo_pending.json paper/main.tex build/main.tex` → build/ で pdflatex 2回(bibtexは不要、main.bbl を手で更新済み)
- 図: `paper/v4/make_figs_v4.py`(図4は `paper/v4/v4_numbers.json` から、図6は版3の画像のラベル修正とパネル(c)削除、図7は本文の数値から描き直し)
- 回答書: `paper/referee_round4.md`(= 共有フォルダの response_to_referees_v4.md)
- 新しい検定: `audit/referee5/`(事前登録 PREREGISTRATION.md はコミット 358951d、計算前にpush済み)、結果 `audit/referee5/results/`、報告 `audit/referee5/REPORT.md`
- 共有フォルダ /mnt/project-files/lsp-v4/: 版4プレビューPDF、回答書、再査読依頼文、このメモ

## 終わった修正(版3→版4)
- タイトル・要旨・結論を「選択効果から切り離せていない弱い関係」に書き換え
- 検出補正値(−0.8〜−1.8)と「conservative」の主張を撤回(4.5節、6.1節、結論、図4)。MC予測1.3–2.1の文を復活
- 「事前に固定」の矛盾を修正(フラグなしDR19の採用は事後判断と明記、コミット7e3200e)
- −0.39/−0.41 の差の理由(ビンの端の取り方)を明記
- 「wrong sign」を削除し、位相の偏りは効果と同じ向きだが1e-4 dexと書き直し
- 温度の符号の食い違い(Kepler −120K、星団 +50K、合同フィット +0.036/100K)を未解明として明記
- f=0.5でAPOGEEが消えること、バルジのDR4とOGLEの3倍差、固定ΔKでの場とバルジの符号差を明記
- 球状星団を「確認」から「矛盾しないが確認ではない」に格下げ(振幅と score_lpv=1 の交絡の向きを明記)
- 主振幅の非累積ビンとヌル(referee3 R2で計算済みだった値)を本文に追加
- 表1を作り直し(重複除去、T_eff>3500列)、付録表A.1を拡充(GALAH、DR19、SkyMapper、2541)
- 図4・図6・図7を作り直し、表2の脚注(−0.36/−0.38)を説明
- 引用追加: Jönsson 2020、Mészáros 2020、McDonald & Trabucchi 2019、Zhang+2023(書誌は記憶ベースで、未照合。要確認)
- 脚注に 862617d と 358951d を追加、A2/A1差を0.095±0.016に統一、マゼラン雲は A_puls<0.02 域にあることを明記

## 追加検定の結果(GALAHとDR19は完了)
- T1 冷たい星を除く: GALAH T>3500K −0.32±0.11、DR19フラグなし −0.73±0.13、合わせて −0.49±0.08(5.8σ)。効果は消えず、むしろ強まる
- T2 脈動振幅 A_puls のビン: 0.01–0.02で GALAH −0.86、DR19 −1.58、≥0.03で +0.27、+0.14(どちらでも0.03付近で符号が変わる)
- T3 XPがない星: GALAH 92星 −0.88±0.43、DR19 150星 −0.67±0.47(APOGEEの+0.91は偶然の可能性が高い)
- T4 重複: APOGEE–GALAH 49、GALAH–DR19 15。DR19から15を除くと −0.53±0.11。暫定の結合値 −0.39±0.06
- T5 XPとの比較: XPはLSP星を DR19で0.015±0.005、GALAHで0.029±0.022 dex 低く読む(APOGEE 0.020)。GALAHとXPの相関は0.69しかない
- T6b DR19でフラグを外すと増える185星はとても金属が少ない(中央値 −0.95〜−1.0)。この星たちだけだと β=−0.16

## まだ終わっていない(宿題、優先順)
1. **APOGEEの再計算**(T1・T2・T3・T4のAPOGEE分、Eq.10+T_effを周期2本以上の1844星で): data.sdss.org への接続がこのセッションでは切られ続けて、allStarLite が取れなかった。`audit/referee5/t_apogee.py` は用意済み。入力は天文ライブラリの audit/samples/build_fresh.parquet(33MB)をそのまま使える: `python audit/referee5/t_apogee.py build_fresh.parquet h03_sample.parquet x OUT.json`。結果を `paper/v4/` の値ファイルに入れて TODO を埋める
2. **T6a**: DR17の1076星がDR19のどのカットで落ちるか(DR19の全ASPCAP表が必要、followup4/s6_dropouts.py が使える)
3. **カタログ参入の偏り**を外部測光(ASAS-SN、ZTF、OGLE)で: 査読で最重要。新しい接続先の許可が要る
4. **球状星団の検出効率補正**(注入回収、振幅勾配+0.71と score_lpv=1 の脱落)
5. **バルジ** DR4(−0.32)とOGLE(−0.94)の3倍差、固定ΔKでの符号差の原因
6. 3D減光マップでの再計算(天文チャンネルの版3.1の続き)
7. 追加引用の書誌確認(Jönsson 2020 など4本)と、未引用の Corsaro 2017、Ardern-Arentsen 2025、Kushwahaa 2026
8. 回答書の TODO 印を最終値で埋める
最終更新: 03:44 UTC
