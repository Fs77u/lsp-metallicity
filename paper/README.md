# Paper draft: metal-poor red giants are more likely to show LSPs

Final pre-submission draft (2026-12-16) for A&A (English, LaTeX). Compile with the A&A class `aa.cls` and `aa.bst`
(not included; download from the A&A author pages), e.g. `latexmk -pdf main.tex`.

- `main.tex` — text. Placeholders: author, affiliation, AI-use statement.
  Compiled without errors (13 pages) with a stand-in class (article + natbib + plainnat) because `aa.cls`
  is not in TeX Live and the A&A site was not reachable; layout must be rechecked with the real class.
- `refs.bib` — references. arXiv-only entries and `Ferraro2006` must be checked on ADS before submission.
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
| 4.3 luminosity profile | #11 `docs/stage3_agb_report.md`, Fig. 3 = `results/stage3_agb/fig_beta_profile.png`; luminosity scales from #21 |
| 4.4 detection efficiency | #20 `docs/stage3_selection_report.md` |
| 4.5 populations, bulge | #25 `docs/stage4_disk_halo_report.md` (`rates_gaia.csv` → Fig. 1); bulge #13 `docs/stage3_mwmc_report.md` (addendum 5) |
| 4.6 globular clusters | #26 `docs/stage4_indep_report.md`, Fig. 5 = `results/stage4_indep/fig_indep_summary.png` |
| 4.7 direct bias tests (APOGEE visits; within-cluster XP; open clusters), Fig. 6 = `figures/fig7_within_clusters.png` | #29 `docs/stage5_visit_report.md`; this branch `docs/stage5_oc_report.md` (`results/stage5_oc/`) |
| 4.8 Pawlak+2023, APOKASC | #18 `docs/stage3_pawlak_report.md`, Fig. 6 = `results/stage3_pawlak/fig_pawlak_apokasc.png` |
| 5 limitations | #21 `docs/pillar_referee_review.md`, #22 (C/O), #9/#13/#20 (Magellanic Clouds) |
| 6 discussion | #15 (astrometry), #19 (O vs Mg), #23 (thermostat), #5 (IR excess) |
| Appendix A | #1 `docs/stage2_metal_report.md`, #18 |

PRs #18–#26 were still open when this draft was written; the figures were copied from their branches.

## Known gaps before submission
1. Check the literature on ADS (arxiv.org and ADS were not reachable from the analysis environment):
   page numbers of `Bellazzini2004`, `Valenti2004`, `Clement2001`, and whether arXiv-only entries are now published.
   `Ferraro2006` was removed: it is the mixing-length paper, not the source of the TRGB relation.
2. Compile with the real `aa.cls` / `aa.bst` and check figure placement.
3. Add the contact e-mail at submission (author F. S., independent researcher; AI-use statement written).
4. Optional analyses suggested by the internal referee: APOGEE visit-by-visit [Fe/H] versus LSP phase;
   a joint Milky Way + Magellanic Cloud model (mass and metallicity separately);
   cross-match of cluster members with Clement et al. (2001).

Done since the first draft: Appendix C expanded, Appendix D (O/Mg, moved out of the main text),
Figs. 3 and 5 redrawn, mechanism tests of PR #28 summarised in Sect. 6.3, Galactic restriction in the title.
