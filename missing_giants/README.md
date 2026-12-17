# missing_giants — Lu+2026「金属の多い明るい巨星の欠損」は変光による金属量のクセで作れるか

- 結果: docs/result_report.md（結論: クセでは作れない。欠損は再現）
- 事前登録: docs/preregistration.md（データ集計より前にコミット、追記も集計前）
- scripts/
  - 01_fetch.py: Gaia DR3 × XGBoost [M/H] の巨星（4 kpc 以内、source_id 2048 区画。遅いので k%4==0 を先に）
  - 01b_fetch_clusters.py: UCC 散開星団の団員候補を TAP アップロードで（引数: UCC の assets ディレクトリ）
  - 01c_fetch_metalrich.py: [M/H] ≥ 0.4 の巨星を全天から（XGBoost 表で ID → アップロード結合）
  - 02_tests.py: R0/T1/T2（事前登録どおり）、02b_allsky_highbin.py: 最高金属ビンだけ全天で再計算
  - 03_t3_t4.py: T3（団内）/ T4（APOGEE、引数: UCC assets, allStarLite.fits）
  - 04_figure.py, 05_explore_apogee.py（探索）
- 実行時間の目安: 01 は 1/4 の空でも 1 時間以上（アーカイブが 60 秒打ち切り）。01b 約 10 分、01c 約 15 分、02 約 6 分。
