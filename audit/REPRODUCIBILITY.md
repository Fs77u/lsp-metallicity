# REPRODUCIBILITY — データ取得から最終結果までの再現手順

監査で実際に走らせた手順を、そのまま上から実行できる形で書く。所要時間は回線次第で約 30〜60 分。
**未実行の段は「未実行」と明記した。**

## 環境

- Python 3.13、`numpy pandas pyarrow astropy scipy statsmodels healpy pymc matplotlib pytest requests`（監査時: statsmodels 0.15.0, healpy 1.20.1, pymc 6.5.0）
- ネットワーク: `data.sdss.org`（APOGEE）、`gea.esac.esa.int`（Gaia TAP）
- 作業場所: 大きなファイルは `$W=/home/user/audit_work`（git に入れない）

## 1. APOGEE DR17（実行済み）

```bash
mkdir -p $W/raw $W/data $W/out
curl -L -o $W/raw/allStarLite.fits  https://data.sdss.org/sas/dr17/apogee/spectro/aspcap/dr17/synspec_rev1/allStarLite-dr17-synspec_rev1.fits   # 1,834,963,200 bytes
curl -L -o $W/raw/astroNN.fits      https://data.sdss.org/sas/dr17/env/APOGEE_ASTRO_NN/apogee_astroNN-DR17.fits                              #   647,328,960 bytes
python audit/scripts/a01_apogee_slim.py $W/raw $W/data
#  -> 733,901 rows; 728,336 with a Gaia EDR3 id; astroNN row alignment: 1 APOGEE_ID mismatch of 733,901 (not investigated)
```

## 2. Gaia DR4（2026-12-18 11:20 UTC 以降に**実行済み**。09:50〜11:00 UTC は TAP が HTTP 503）

```bash
python audit/scripts/a02_fetch_gaia.py $W/data/apogee_slim.parquet $W/gaia
python audit/scripts/a03_build.py $W/data/apogee_slim.parquet $W/gaia $W/data/build_fresh.parquet
```
`a02` は EDR3→DR4 の ID 対応を `gaiadr4.dr3_neighbourhood` で取る。実際の列名は `source_id`（DR4）, `dr3_source_id`, `angular_distance`,
`magnitude_difference`, `proper_motion_propagation`, `probable_match`（初版の `dr4_source_id` は誤りで修正済み）。
結果: 78,606 EDR3 ID → 101,049 行（候補込み）→ 78,597 星、うち score_lpv≥3 が 5,998。主標本 2,724 星、β = −0.359 ± 0.114。
EDR3 と DR4 で ID が変わったのは主標本の 19 星（C2 の影響は無視できる）。追加検証は [followup/FOLLOWUP_REPORT.md](followup/FOLLOWUP_REPORT.md) の末尾。

### 2'. 代わりに実行した手順（Gaia 側はプロジェクトの共有表）

```bash
python audit/scripts/a03_build.py $W/data/apogee_slim.parquet --project \
    /mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet $W/data/build_projgaia.parquet
#  -> APOGEE after dedup 651,624; 9,240 DR4 LPV (score>=3) rows
```
この場合、LSP 判定・楕円体判定・視差・XP 金属量はプロジェクトの値。APOGEE 側（重複除去・品質・金属量・光度）は監査コードの値。
LSP・楕円体判定は、別途 `lpv_rv.parquet` の生の Fourier 配列から独立に再計算し、重なる 1,326 星で 100% 一致することを確かめた（手順 6）。

## 3. APOGEE 主結果と頑健性（実行済み）

```bash
python audit/scripts/a04_apogee_reanalysis.py $W/data/build_projgaia.parquet $W/out/indep
#  -> 2,723 stars, 1,291 LSP, beta = -0.3592 +- 0.1145 (paper: -0.36 +- 0.12, 2,723)
#     indep_models.csv (40 variants), indep_offset_scan.csv (delta 0..0.10), indep_diag.json
python audit/scripts/a05_bayes_h0h1h2.py   $W/data/build_projgaia.parquet $W/out/indep     # PyMC, ~40 s
python audit/scripts/a10_heterogeneity.py  $W/data/build_projgaia.parquet $W/out/indep
```

## 4. 選択効果（実行済み）

```bash
python audit/scripts/a09_collider.py $W/data/apogee_slim.parquet /mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet $W/out/indep
python audit/scripts/a08_classification.py $W/data/build_projgaia.parquet \
    /mnt/project-files/stage3_agb/stage3_stars.parquet /mnt/project-files/stage4_disk_halo/kinematics_gaia.parquet $W/out/indep
```

## 5. XP 174,290 星（実行済み、約 10 分）

```bash
python audit/scripts/a06_xp_spatial.py /mnt/project-files/stage3_agb/stage3_stars.parquet \
    /mnt/project-files/stage4_disk_halo/kinematics_gaia.parquet $W/out/xp
#  -> n = 174,290, beta = -0.4410 +- 0.0158 (paper -0.441 +- 0.016)
```

## 6. 生の Fourier 配列からの独立判定・楕円体の取り残し（実行済み）

```bash
python audit/scripts/a12_rv_subset.py /mnt/project-files/anomaly-data/lpv_rv.parquet $W/data/build_projgaia.parquet \
    /mnt/project-files/stage3_agb/stage3_stars.parquet /mnt/project-files/stage4_disk_halo/kinematics_gaia.parquet $W/out/indep
python audit/scripts/a13_period_ratio.py /mnt/project-files/anomaly-data/lpv_rv.parquet \
    /mnt/project-files/stage3_agb/stage3_stars.parquet /mnt/project-files/stage4_disk_halo/kinematics_gaia.parquet $W/out/indep
```

## 7. 球状星団（実行済み、団員表はプロジェクトのもの）

```bash
python audit/scripts/a07_globular_clusters.py results/stage2_massloss/gc_lpv_members.csv $W/out/gc
```

## 8. 図とテスト

```bash
cp $W/out/indep_* $W/out/gc_gc* audit/results/; cp $W/out/xp_xp_spatial.json audit/results/xp_spatial.json
cd audit && python scripts/a11_figure.py && cd ..
python -m pytest -q audit/tests tests theory/tests
```

## 再現できなかったもの・していないもの

| 項目 | 理由 |
|---|---|
| 26,000 回の注入回収 | 観測時刻・個別測光の中間データが共有されておらず、DataLink も停止 |
| APOGEE visit 別スペクトルの再解析 | apStar 3,005 ファイルの再取得が必要。時間の都合で未実施 |
| 星震学質量（APOKASC-3）の独立検定 | 未実施（論文の結果の読み取り評価のみ） |
| 球状星団の団員判定（Vasiliev & Baumgardt 2021 との照合） | 未実施（プロジェクトの団員表を使用） |
| OGLE-III バルジ・マゼラン雲 | 未実施 |

## プロジェクト本体の再現性について

- 主結果のスクリプトは入力を `/home/user/work/`（使い捨てのコンテナ）に置く前提で、取得クエリの日付・行数・ハッシュが記録されていない。
- 監査で再現できたのは、共有フォルダ `/mnt/project-files/` に中間表が残っていたから。**共有フォルダはプロジェクト外の第三者には見えない。**
- 投稿前に、(1) 中間表（APOGEE×DR4 の 9,240 行、XP 広域 344,800 行、球状星団 2,570 行）を Zenodo 等に DOI 付きで置く、(2) 取得スクリプトに日付と行数の検査を入れる、ことを強く勧める。
