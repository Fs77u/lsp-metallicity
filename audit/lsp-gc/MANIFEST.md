# MANIFEST: lsp-gc (round → pre-registration → code → results)

Naming: round N's pre-registration is PREREG{N}.md (round 1 is PREREG.md), frozen by PREREG{N}_FREEZE.txt
(sha256 of the .md and the UTC freeze time, written before any computation of that round). Code is code/run_round{N}.py
(round 1: code/run_prereg.py), output results/round{N}_results.json (round 1: results/prereg_results.json).
Verify a pre-registration: `sha256sum PREREG{N}.md` must equal the hash in PREREG{N}_FREEZE.txt.
Files NOT pre-registered (exploratory): code/explore_*.py → results/explore_*.json, code/make_table_ann.py → results/table1_ann.*.
Shared code: code/common.py (data assembly; set REPO and TH paths), stats.py, within.py, gcfe.py (within-GC estimator),
run_round2_apogee.py (APOGEE sample builder), fetch*.py (data download, Gaia archive and GALAH DataCentral).
All file hashes at hand-off: SHA256SUMS.txt. When importing into the repository, keep file names and contents unchanged
so the freeze hashes stay checkable (moving them into a folder is fine).

| round | pre-registration | freeze record | sha256 | frozen (UTC) | code | results |
|---|---|---|---|---|---|---|
| 1 | PREREG.md | PREREG_FREEZE.txt | 0064988627a7… | 2026-12-19T04:26:13Z | code/run_prereg.py ✓ | results/prereg_results.json ✓ |
| 2 | PREREG2.md | PREREG2_FREEZE.txt | a3792eb00975… | 2026-12-19T04:44:18Z | code/run_round2.py ✓ | results/round2_results.json ✓ |
| 3 | PREREG3.md | PREREG3_FREEZE.txt | bacf9d606010… | 2026-12-19T04:46:42Z | code/run_round3.py ✓ | results/round3_results.json ✓ |
| 4 | PREREG4.md | PREREG4_FREEZE.txt | c5657af66ef6… | 2026-12-19T04:48:46Z | code/run_round4.py ✓ | results/round4_results.json ✓ |
| 5 | PREREG5.md | PREREG5_FREEZE.txt | ff13e6ab722c… | 2026-12-19T04:51:05Z | code/run_round5.py ✓ | results/round5_results.json ✓ |
| 6 | PREREG6.md | PREREG6_FREEZE.txt | 8f3e7e73fa5f… | 2026-12-19T04:53:08Z | code/run_round6.py ✓ | results/round6_results.json ✓ |
| 7 | PREREG7.md | PREREG7_FREEZE.txt | 76c7e29c5b2a… | 2026-12-19T04:53:47Z | code/run_round7.py ✓ | results/round7_results.json ✓ |
| 8 | PREREG8.md | PREREG8_FREEZE.txt | 64b4b41137a8… | 2026-12-19T04:58:52Z | code/run_round8.py ✓ | results/round8_results.json ✓ |
| 9 | PREREG9.md | PREREG9_FREEZE.txt | d40fbf372c70… | 2026-12-19T05:01:29Z | code/run_round9.py ✓ | results/round9_results.json ✓ |
| 10 | PREREG10.md | PREREG10_FREEZE.txt | f7d2fd88a9c6… | 2026-12-19T05:02:36Z | code/run_round10.py ✓ | results/round10_results.json ✓ |
| 11 | PREREG11.md | PREREG11_FREEZE.txt | fb75a7f23b92… | 2026-12-19T05:03:49Z | code/run_round11.py ✓ | results/round11_results.json ✓ |
| 12 | PREREG12.md | PREREG12_FREEZE.txt | 88bc7202f535… | 2026-12-19T05:04:56Z | code/run_round12.py ✓ | results/round12_results.json ✓ |
| 13 | PREREG13.md | PREREG13_FREEZE.txt | ded169704d46… | 2026-12-19T05:14:54Z | code/run_round13.py ✓ | results/round13_results.json ✓ (re-run 06:09Z after an output-path fix; numbers identical to RESULTS.md) |
| 14 | PREREG14.md | PREREG14_FREEZE.txt | f53ac7f314f0… | 2026-12-19T05:18:23Z | code/run_round14.py ✓ | results/round14_results.json ✓ |
| 15 | PREREG15.md | PREREG15_FREEZE.txt | 3460d8d33968… | 2026-12-19T05:18:54Z | code/run_round15.py ✓ | results/round15_results.json ✓ |
| 16 | PREREG16.md | PREREG16_FREEZE.txt | 5d0bfb54a895… | 2026-12-19T05:21:27Z | code/run_round16.py ✓ | results/round16_results.json ✓ |
| 17 | PREREG17.md | PREREG17_FREEZE.txt | f259a6c33e81… | 2026-12-19T05:27:22Z | code/run_round17.py ✓ | results/round17_results.json ✓ |
| 18 | PREREG18.md | PREREG18_FREEZE.txt | b28826947f39… | 2026-12-19T05:34:26Z | code/run_round18.py ✓ | results/round18_results.json ✓ |
| 19 | PREREG19.md | PREREG19_FREEZE.txt | 8c9d01471441… | 2026-12-19T05:37:11Z | code/run_round19.py ✓ | results/round19_results.json ✓ |
| 20 | PREREG20.md | PREREG20_FREEZE.txt | 461eaa8336d8… | 2026-12-19T05:38:46Z | code/run_round20.py ✓ | results/round20_results.json ✓ |
| 21 | PREREG21.md | PREREG21_FREEZE.txt | 512d94ccbe6b… | 2026-12-19T05:41:34Z | code/run_round21.py ✓ | results/round21_results.json ✓ |
| 22 | PREREG22.md | PREREG22_FREEZE.txt | 41a0c4691cab… | 2026-12-19T05:42:36Z | code/run_round22.py ✓ | results/round22_results.json ✓ |
| 23 | PREREG23.md | PREREG23_FREEZE.txt | 2efd642792f0… | 2026-12-19T05:43:55Z | code/run_round23.py ✓ | results/round23_results.json ✓ |
| 24 | PREREG24.md | PREREG24_FREEZE.txt | c0e5840e02fc… | 2026-12-19T05:47:54Z | code/run_round24.py ✓ | results/round24_results.json ✓ |
| 25 | PREREG25.md | PREREG25_FREEZE.txt | f3388c630f0f… | 2026-12-19T05:50:59Z | code/run_round25.py ✓ | results/round25_results.json ✓ |
| 26 | PREREG26.md | PREREG26_FREEZE.txt | f3c3ced7b21c… | 2026-12-19T05:52:15Z | code/run_round26.py ✓ | results/round26_results.json ✓ |
| 27 | PREREG27.md | PREREG27_FREEZE.txt | ff6666f7adf3… | 2026-12-19T05:53:24Z | code/run_round27.py ✓ | results/round27_results.json ✓ |
| 28 | PREREG28.md | PREREG28_FREEZE.txt | 087e3a685948… | 2026-12-19T05:54:51Z | code/run_round28.py ✓ | results/round28_results.json ✓ |
| 29 | PREREG29.md | PREREG29_FREEZE.txt | f01b006901a1… | 2026-12-19T05:55:35Z | code/run_round29.py ✓ | results/round29_results.json ✓ |
| 30 | PREREG30.md | PREREG30_FREEZE.txt | eecf110ea7c7… | 2026-12-19T05:57:24Z | code/run_round30.py ✓ | results/round30_results.json ✓ |
| 31 | PREREG31.md | PREREG31_FREEZE.txt | 62dc4568de7d… | 2026-12-19T06:09:31Z | code/run_round31.py ✓ | results/round31_results_F1.json, round31_results_F2.json ✓ (`python run_round31.py F1` / `F2`) |

Exploratory (post hoc) files from rounds 30–31: code/explore_r30_flags.py, explore_r30_field_flags.py, explore_r31_gcF1.py → results/explore_r30_flags.json, explore_r30_field_flags.json, explore_r31_gcF1.json.
