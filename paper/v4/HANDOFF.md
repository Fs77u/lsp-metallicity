# 引き継ぎメモ: LSP論文 版4(天文チャンネルへ)

更新: 2026-12-19(このファイルは16:00 JSTまで更新される。最後の更新時刻は末尾)

## 場所
- リポジトリ: Fs77u/lsp-metallicity、ブランチ **claude/lsp-v4-referee5**(claude/project-thread-24y7x1 から分岐。mainには未マージ、既存ブランチは書き換えていない)
- 本文: `paper/main.tex`(TODO-○○ の印が残っている所がAPOGEE待ちの数字。`paper/v4/fill_todo.py` で値を差し込んでからビルド)
  - 差し込み値: 最終版 `paper/v4/todo_final.json`(古い暫定版 todo_pending.json は使わない)
  - ビルド: aa.cls と linenoaa.sty は天文ライブラリの arxiv_submission/lsp_metallicity_arxiv_v2.tar.gz から取り出す。`python paper/v4/fill_todo.py paper/v4/todo_final.json paper/main.tex build/main.tex` → build/ で pdflatex 2回(bibtexは不要、main.bbl を手で更新済み)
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

## 追加検定の結果(3サーベイと球状星団、すべて計算済み)
- APOGEEは data.sdss.org に接続できず元データが取れなかったので、天文ライブラリの stage4_apogee/stage4_apogee_stars.parquet に Gaia から Fourier モデルを足して作り直した(`audit/referee5/make_apogee_from_project.py`、2,723星、β=−0.359±0.115 を完全再現)。事前登録からのずれとして回答書とREPORTに明記
- T1 冷たい星を除く: T>3500K で APOGEE −0.47±0.13、GALAH −0.32±0.11、DR19 −0.73±0.13、合わせて **−0.49±0.07(6.9σ、事前登録の判定「robust」)**
- T2 脈動振幅のビン: 0.01–0.02 で合わせて −1.17±0.15、0.02–0.03 で −1.17±0.20、≥0.03 で +0.29±0.12(振幅を共変量にすると −0.09±0.13)
- T3 XPがない星: GALAH・DR19では負の傾き(APOGEEの+0.91は偶然の可能性大)。APOGEEの166星はGのエポック数が少ない(569対658)ことだけが有意。影響力上位1%の27星は金属の少ない暖かい非LSP星が中心
- T4 重複を1回に: 結合値 **−0.38±0.06**(N=7,176)
- T5 XPとの比較: XPはLSP星をDR19で0.015、GALAHで0.029 dex低く読む(APOGEE 0.020)。GALAHとXPの相関は0.69だけ
- T6b DR19でフラグを外すと増える185星はとても金属が少ない(この星たちだけだと β=−0.16)
- T7 球状星団(事前登録の追加 abcce9a): 脈動の強さをそろえると傾きが逆転(+1.00±0.45)。星団は場の結果を支持しない、と書き直し済み。場の星では同じ操作で傾きが強まる(−0.45→−0.69、探索的)
- Eq.10+T_eff(APOGEEの周期2本以上の1,842星): −0.37→−0.14(周期比の定義は逆に強まる)
- 探索的: GALAHでもカタログ入りの偏り(−0.69±0.06)、score別の傾き、GALAH・DR19での周期比+T_eff

## 並行スレッドの結果(参考)
- /mnt/project-files/lsp-theory/(REPORT_ja.md、RESULTS.md、HANDOFF.md)、ブランチ claude/lsp-theory-prereg。「脈動が強い星で効果が消える」切り替え説は不支持、LSPの揺れ幅自体はどの脈動の強さでも低金属ほど大きい。版4の4.3節に探索的な補足として1文入れた。13:26 の追加結果(GALAHの冷たい星で金属量のばらつき約0.9 dex、共通目盛りで3サーベイがそろう)も探索的として1文追加。APOGEEは版4でも同じ2,723星の再構築を使用済み

## まだ終わっていない(宿題、優先順)
1. **APOGEEを事前登録どおりの標本で確認**(任意): 天文ライブラリの audit/samples/build_fresh.parquet(2,724星)で `python audit/referee5/t_apogee.py build_fresh.parquet h03_sample.parquet x OUT.json` を流し、プロジェクト表(2,723星)の結果と同じか確かめる。BP/RP excess factor の取得がTAPのエラーで失敗したので、列名を確かめて取り直す
2. **T6a**: DR17の1076星がDR19のどのカットで落ちるか(DR19の全ASPCAP表が必要、followup4/s6_dropouts.py が使える)
3. **カタログ参入の偏り**を外部測光(ASAS-SN、ZTF、OGLE)で: 査読で最重要。新しい接続先の許可が要る
4. **球状星団の検出効率補正**(注入回収、振幅勾配+0.71と score_lpv=1 の脱落)
5. **バルジ** DR4(−0.32)とOGLE(−0.94)の3倍差、固定ΔKでの符号差の原因
6. 3D減光マップでの再計算(天文チャンネルの版3.1の続き)
7. 追加引用4本は書誌を照合済み(Mészárosは題名のみ照合)。未引用の Corsaro 2017、Ardern-Arentsen 2025、Kushwahaa 2026
8. 本文の TODO 印は `paper/v4/todo_final.json` で埋めてからビルドする(main.tex には印を残してある)


## 13:39以降の追加: 外部AI(Gemini)の版4再査読(判定: Major Revision)への対応
- 済: 数字の統一(APOGEEは2,723で統一、2,724は「新しい照合」の所だけでそう明記。DR19の185と179の違いを本文で説明。χ²は重複除去後3.5、版3方式3.7)
- 済: 要旨の結果を「見かけの関連(選択効果と系統誤差から切り離せていない)」で始め、事前登録どおりの結合値 −0.45±0.07(3サーベイが食い違う、χ²=12.2)も要旨に戻した。6.3節と結論7を短縮
- 済(事前登録 2c163c3 → 計算): T8 広連星の伴星37個をGALAH DR4とGaia DR3/DR4 GSP-Specで照合 → 品質フラグを通る分光金属量は0個、「検証不可」。GSP-Phot(11個)は主星と無相関で使えない
- 済(代理計算): T9 XPの目盛りの縮み(0.77、0.57)と振幅依存のずれ(−0.23〜−0.29 dex/dex)をAPOGEEの2,557星でシミュレーション → XPの傾きは最大約1.6倍急に出る。広いサンプルの −0.441 は補正すると −0.27〜−0.49(実測比1.37なら −0.32)。符号は変わらない
- 回答書の末尾に「Response to the external re-review of version 4」を追加

## 宿題に追加(16:00以降、天文チャンネルへ)
A. **広いサンプル(stage3)そのもので T9 をやり直す**: 今回は表が手元になく(48MB)、APOGEE星での代理計算しかしていない。XPの目盛り補正(縮みと振幅依存のずれ)と一定のずれ −0.020 dex を同時に入れて β を出し直す
B. **広連星の伴星をAPOGEE/SDSS-V、LAMOST、Zhang+2023のXPカタログで照合**(このセッションからは接続できなかった。リストは results/stage4_indep/wb_pairs_targets.csv、c_source_id はDR4の番号)
C. 上の「まだ終わっていない」1〜8はそのまま残っている
最終更新: 04:46 UTC
