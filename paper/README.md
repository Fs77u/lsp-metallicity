# Paper: metal-poor red giants are more likely to show LSPs

Version 2 (2026-12-19; version 1 = arXiv version of 2026-12-16), in the A&A style (English, LaTeX). Compile with the A&A class `aa.cls`, `linenoaa.sty` and `aa.bst`
(not included; download from the A&A author pages): `pdflatex main; bibtex main; pdflatex main; pdflatex main`
(`latexmk -halt-on-error` can stop on the first pass with an "Output loop" error).

- `main.tex` — text. Author: Shoya Fukumoto (independent researcher); AI use is described in the acknowledgements.
- `refs.bib` — references, checked against arXiv metadata and publisher pages on 2026-12-16.
- `make_figures.py` — draws Figs. 1, 3, 4, 5 (`python paper/make_figures.py`; Fig. 3/5 read `figures/*.csv`).
- `figures/` — Figs. 2 and 6 are copied from the analysis branches.
- `referee_round2.md` — two harsh referee passes and an external report, with responses.
- `checks/referee2_checks.py`, `checks/referee3_checks.py` — checks for those reports.
- `checks/referee_checks.py` — robustness checks requested by the internal (Gemini) referee:
  small-amplitude, multi-visit, RGB-only + [C/O], and globular-cluster RUWE / radius cuts
  (`python paper/checks/referee_checks.py <stage4_apogee_stars.parquet> <gc_lpv_members.csv>`).

## Where each number comes from

| Paper section | Source (PR, report) |
|---|---|
| 4.2 APOGEE β=-0.36±0.12 | #19 `docs/stage4_apogee_report.md`, Fig. 2 = `results/stage4_apogee/fig_apogee_summary.png` |
| 4.3 replications (GALAH DR4, SDSS-V DR19, headline −0.39±0.06), temperature, LSP boundary, quiet stars, catalogue entry | `audit/followup3/REPORT.md` (GALAH), `audit/followup4/REPORT.md` (DR19, pooled fit), `audit/followup/FOLLOWUP_REPORT.md` (period ratio, T_eff matching, within-cluster APOGEE), `audit/followup5/REPORT.md` (quiet stars, cut sensitivity, boundary, catalogue entry, headline) |
| 4.4 luminosity profile | #11 `docs/stage3_agb_report.md`, Fig. 3 = `results/stage3_agb/fig_beta_profile.png`; luminosity scales from #21 |
| 4.5 detection efficiency | #20 `docs/stage3_selection_report.md` |
| 4.6 populations, bulge | #25 `docs/stage4_disk_halo_report.md` (`rates_gaia.csv` → Fig. 1); bulge #13 `docs/stage3_mwmc_report.md` (addendum 5) |
| 4.7 globular clusters | #26 `docs/stage4_indep_report.md`; amplitude confound `audit/STATISTICAL_REANALYSIS.md` §7, Fig. 5 = `results/stage4_indep/fig_indep_summary.png` |
| 4.8 direct bias tests (APOGEE visits; within-cluster XP; open clusters), Fig. 6 = `figures/fig7_within_clusters.png` | #29 `docs/stage5_visit_report.md`; this branch `docs/stage5_oc_report.md` (`results/stage5_oc/`) |
| 4.9 Pawlak+2023, APOKASC | #18 `docs/stage3_pawlak_report.md`, Fig. 6 = `results/stage3_pawlak/fig_pawlak_apokasc.png` |
| 5 limitations | #21 `docs/pillar_referee_review.md`, #22 (C/O); SkyMapper `audit/photometric_feh/REPORT.md`; Magellanic Clouds `audit/mc/REPORT.md` and #9/#13/#20; open clusters `audit/followup2/REPORT.md` |
| 6 discussion | #15 (astrometry), #19 (O vs Mg), #23 (thermostat), #5 (IR excess), #28 and #33 `docs/stage6_tdc_report.md` (time-dependent convection) |
| Appendix C (Magellanic Clouds) | `audit/mc/REPORT.md` (pre-registered tension test), #9/#13/#20/#32 |
| Appendix A | #1 `docs/stage2_metal_report.md`, #18 |


## arXiv version (2026-12-16)
- Compiled with the real `aa.cls` (A&A package v9.x, with `linenoaa.sty`; both bundled in the arXiv tarball, not in this repo): 12 pages, no errors or overfull boxes.
  Build: `pdflatex main; bibtex main; pdflatex main; pdflatex main`. The tarball contains `main.tex`, `main.bbl`, `aa.cls`, `linenoaa.sty`, `figures/`.
- Preprint header ("Preprint, not peer reviewed"), line numbers off, placeholder e-mail removed.
- References checked against arXiv metadata and publisher pages: CourtneyBarrer2026, Pawlak2023 (now A&A 682, A88, 2024), Pinsonneault2025, Trabucchi2025, Ahmad2025 updated; Mowlavi2026 in press; five 2026 preprints still unpublished.

## Version 2 (2026-12-19)
- Prompted by the adversarial audit in `audit/` (verdict B: association robust, interpretation needs more work). Adds Sect. 4.3 and Table 1 (GALAH DR4 and SDSS-V DR19 replications, combined β=−0.39±0.06), the temperature, LSP-boundary, quiet-star and catalogue-entry results, the globular-cluster amplitude confound, the SkyMapper null, and a rewritten Magellanic-Cloud paragraph and Appendix C (pre-registered verdict "tension"). States that XP is not independent of APOGEE, and corrects the statement on DR4 epoch photometry.
- New references Buder2025, SDSS2025, Ting2019, Huang2022 (checked against arXiv / GALAH publication list on 2026-12-19).
- Compiled with the real `aa.cls`: 14 pages, no errors, no overfull boxes. `aa.bst` was not reachable from the build environment, so the four new entries were added to `main.bbl` by hand in the aa format.

## Status
All analysis branches cited above are merged into the default branch together with this version. The repository was renamed from `lsp-massloss` to `lsp-metallicity` (old URLs redirect).
