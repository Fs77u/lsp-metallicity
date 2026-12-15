# Paper draft: metal-poor red giants are more likely to show LSPs

First full draft for A&A (English, LaTeX). Compile with the A&A class `aa.cls` and `aa.bst`
(not included; download from the A&A author pages), e.g. `latexmk -pdf main.tex`.

- `main.tex` — text. Placeholders: author, affiliation, AI-use statement, Appendix C (to be expanded).
- `refs.bib` — references. arXiv-only entries and `Ferraro2006` must be checked on ADS before submission.
- `make_figures.py` — draws Fig. 1 and Fig. 4 (`python paper/make_figures.py`).
- `figures/` — Figs. 2, 3, 5, 6 are copied from the analysis branches.

## Where each number comes from

| Paper section | Source (PR, report) |
|---|---|
| 4.2 APOGEE β=-0.36±0.12 | #19 `docs/stage4_apogee_report.md`, Fig. 2 = `results/stage4_apogee/fig_apogee_summary.png` |
| 4.3 luminosity profile | #11 `docs/stage3_agb_report.md`, Fig. 3 = `results/stage3_agb/fig_beta_profile.png`; luminosity scales from #21 |
| 4.4 detection efficiency | #20 `docs/stage3_selection_report.md` |
| 4.5 populations, bulge | #25 `docs/stage4_disk_halo_report.md` (`rates_gaia.csv` → Fig. 1); bulge #13 `docs/stage3_mwmc_report.md` (addendum 5) |
| 4.6 globular clusters | #26 `docs/stage4_indep_report.md`, Fig. 5 = `results/stage4_indep/fig_indep_summary.png` |
| 4.7 Pawlak+2023, APOKASC | #18 `docs/stage3_pawlak_report.md`, Fig. 6 = `results/stage3_pawlak/fig_pawlak_apokasc.png` |
| 5 limitations | #21 `docs/pillar_referee_review.md`, #22 (C/O), #9/#13/#20 (Magellanic Clouds) |
| 6 discussion | #15 (astrometry), #19 (O vs Mg), #23 (thermostat), #5 (IR excess) |
| Appendix A | #1 `docs/stage2_metal_report.md`, #18 |

PRs #18–#26 were still open when this draft was written; the figures were copied from their branches.

## Known gaps before submission
1. Check the literature on ADS (arxiv.org and ADS were not reachable from the analysis environment).
2. Expand Appendix C (Magellanic Clouds) or move it to a separate paper.
3. Fig. 3 and Fig. 5 were made for internal reports; redraw in a common style.
4. Decide whether the oxygen/magnesium test (Sect. 6.3) stays in the paper.
5. Fill in author, affiliation and the AI-use statement required by A&A.
