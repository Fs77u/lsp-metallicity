# RESPONSE LETTER AUDIT — `response_to_referees_v4.md` against the Version 4 manuscript

Independent final referee, 19 December 2026. Sources: `lsp_metallicity_v4_preview.pdf` (text extracted),
`paper/main.tex` and `audit/referee5/` on branch `claude/lsp-v4-referee5` (commit 87acdb8, cloned read-only),
the first v4 re-review (user message of 04:39 UTC). Exempted items (not graded): external photometry for entry,
GC injection–recovery, bulge factor-of-three cause, 3-D extinction, DR17 1,076-star anatomy.

Classes: **R** resolved · **P** partly resolved · **U** unresolved · **X** incorrectly answered (the response says
something the manuscript or code does not support). "Computed" = checked by running code (see `analysis/`).

## Part 1 (first and second reports)

| item | letter | verdict | evidence and remaining issue |
|---|---|---|---|
| R1-1 variability bias | open | U (honestly stated) | Abstract, Sect. 5, Concl. 3(iii). Table 2 shows ∆0 = +0.02 dex halves, +0.04 removes the APOGEE slope; within-GC APOGEE δ = −0.03 ± 0.06 cannot exclude. Not exempted, but no data in hand can close it. |
| R1-2 MC and bulge | fixed/partly | P | 588-star numbers now in Sect. 6.3 (+0.01±0.05, +0.05±0.04; +0.15±0.05, +0.15±0.04). Detection-corrected values removed (Sect. 4.5, Fig. 4). But Concl. 4 still says "The bulge gives the same sign" without saying that the 588-star common subsample is null/reversed; Sect. 4.10 calls the MCs "neither confirm nor refute" although the common-algorithm ratio is 6.9σ below expectation. Joint Galactic+MC model open. |
| R1-3 degeneracies | partly | P | T1 done (Table 1 column). T_eff contradictions stated (Sect. 4.3). Independent T_eff absent. |
| R1-4 Berkson | fixed | R | Sect. 4.3: −0.48 ± 0.11 against null with same edges; non-cumulative bins with null given. |
| R1-5 Eq. 10, emulator | partly | P | f = 0.5 result stated in abstract and Sect. 4.3. Computed β(f) curve (SELECTION_BIAS §3.4) shows the APOGEE dependence is monotonic (+0.05 at f=0.3 to −0.45 at f=2) and much weaker in GALAH/DR19; the paper reports only f = 0.3/0.5/0.7 combined and f = 0.5 APOGEE. Real-epoch injection–recovery open. |
| R1-6 globular clusters | fixed/new test | P | Downgraded (Sect. 4.7, abstract, Concl. 4). But Sect. 4.7 now overclaims in the other direction: "the cluster slope is fully accounted for by the larger pulsation amplitudes" — the adjusted model is quasi-separated (28% failed fits, "grey") and adjusts for part of the outcome definition. |
| R1-7 luminosity control | fixed | P | −0.39/−0.41 explained. Latent-variable model and ΔK per survey "open" in the letter; computed here (STAT §4): coupling does not create a spurious slope; ΔK vs M_Ks moves β by ≤ 0.1. |
| R1-8 parallax, SIMEX, Kepler | fixed | R (minor open) | 862617d in footnote; Fig. 6c removed; Sect. 4.9 describes sign change. Correlated-error SIMEX and multiple-testing correction open (not done anywhere in v4). |
| R1-9 Pawlak 2024 | fixed | R | Label corrected. |
| R1-10 LLM-led analysis | partly | P | Acknowledgements unchanged; number-change list provided in letter. Acceptable. |
| R1-11 references | fixed | P | Four references added to the bibliography (checked in PDF). DOIs **not verified in this session** (api.crossref.org and export.arxiv.org are not reachable from here). HANDOFF says "書誌は記憶ベースで未照合" for the additions, later "照合済み (Mészáros は題名のみ)" — the letter does not say how they were verified. |

| R2-1 paired XP; missing-XP | partly | **X (one number)** | Letter: "removing the top 1% gives −0.51 ± 0.12 (audit code; v3 quoted −0.56)". Manuscript Sect. 4.2 still says "steepens the full-sample slope to −0.56 ± 0.12". `audit/referee5/results/t_apogee.json`: −0.514 ± 0.123. The rest (GALAH −0.88, DR19 −0.67 for no-XP stars; G-epoch KS) is in Sect. 4.2. `TODO-T3a`/`TODO-T3-APO` markers remain in main.tex. |
| R2-2 GC [Fe/H] ≤ −1.5 | fixed | R | Sect. 4.8: δ = −0.06 ± 0.07 (74). |
| R2-3 visit test | fixed | R | Sect. 4.8 says sign of effect, ~1e−4 dex; (S/N)²-weighted phase and ASPCAP check stated as not done. |
| R2-4 carbon stars, score | partly | P | Score splits for GALAH/DR19 in Sect. 4.3. Carbon removal in XP wide sample and bulge, RV-period classification open. |
| R2-5 mass, MC depth, bulge, harmonics | fixed | P | A2/A1 0.095 ± 0.016 stated; bulge ×3 stated as not understood (exempted). Field mass indicator open. |
| R2-6 figure/text | fixed | P | Table 1 de-duplicated, Fig. 4 redrawn, Table 2 footnote, Table A.1. Remaining: DFBETA number (above); TODO markers; abstract sentence on 0.04 dex misattached. |
| R2-7 / R2-8 | no change / see R1-11 | — | — |

## Part 2 (contradictions and overstatements of version 3)

| item | letter | verdict | evidence |
|---|---|---|---|
| Table 1 duplicates | fixed | R | Table 1 note b; N = 7,176. |
| −0.39 vs −0.41 | fixed | R | Sect. 4.3. |
| "fixed in advance" | fixed | R | Sect. 4.3: flag-free choice stated as post hoc. But the abstract still leads with the post hoc combination first (see Part 3.2 / re-review 2). |
| 2,541/2,557 | partly | P | Probable cause stated; confirmation pending (TODO marker). |
| Old figures, small errors | fixed | P | See R2-6. |
| Detection-corrected values, "conservative" | fixed | R | Sects. 4.5, 5, 6.1, 7. |
| "Wrong sign" | fixed | R | Sect. 4.8. |
| T_eff contradictions | fixed in text | R (text) / U (substance) | Sect. 4.3. |
| Eq. 10 vs period ratio with T_eff | new test | R | Sect. 4.3: 1,842 stars, −0.37 → −0.14 vs −0.39 → −0.72. |
| GALAH T_eff matching | fixed | R | Sect. 4.3. |
| Title | fixed | P | New title, but "weak association" names a size that is not established and omits the conditioning on catalogue entry and on the dominant-period definition (FINAL report §10; REQUIRED A1). |

## Part 3 (potentially fatal problems)

| item | letter | verdict | evidence |
|---|---|---|---|
| 3.1 catalogue entry | partly/open | P | GALAH entry slope (−0.69 ± 0.06) reproduced by this referee from `universe.parquet`. Abstract and Concl. 3(i) name the problem. Not done (and not exempted, because they need no new data): a statement of the estimand, bounds on the parent-population slope, a forward model with the measured amplitude relations. Computed here: Manski bounds −0.72 to +0.37; toy forward model gives −0.29 to +0.60 with no intrinsic dependence (SELECTION_BIAS §3). The external-photometry test itself is exempted. |
| 3.2 DR19 flag_bad | new test | P | T6b in Sect. 4.3 (185 stars, −0.16 ± 0.27; P(flag) −3.9 ± 0.3). Consequence not drawn: with an unresolved choice, the pre-registered value should remain the headline; abstract gives the post hoc value first. T6a exempted. |
| 3.3 GC amplitude, score-1 | new test | P | T7 reported correctly (+1.00 ± 0.45; model quasi-separated, grey). Interpretation overstated ("fully accounted for"); the field/cluster opposite response has an arithmetic explanation (STAT §5) that the paper says it "cannot explain". Injection–recovery exempted. |
| 3.4 APOGEE < 3,500 K | new test | R (with caveat) | Table 1 column; Sect. 4.3. "Robust" and "6.9σ" are common-effect; random-effects interval (−1.02, +0.02) (computed). |
| 3.5 XP compression | partly | P | T9 proxy propagation (Sect. 5: factor 1.10–1.62). Wide-sample rerun open. |
| 3.6 bulge | open | exempted | Factor of three exempted; fixed-ΔK sign difference stated as unexplained. |
| 3.7 cross-calibration | new test | R | T5 in Sect. 4.3. Within-cluster δ for GALAH/DR19 not possible (stated). |
| 3.8 f = 0.5 | fixed | R | Abstract and Sect. 4.3. |
| 3.9 DFBETA, 411 visits | partly | **X (number)** / P | See R2-1 (−0.56 vs −0.51). The letter repeats the 411-star sentence twice ("[open] … acknowledged. [open]"). |

## Part 4 (minimum for "major")
1. Entry with external photometry — exempted; non-cumulative A_puls bins done (R).
2. DR19/T_eff/XP-missing/DFBETA — done except 1,076 (exempted). DFBETA number inconsistent (X).
3. Cross-calibration, de-duplication — done (R).
4. GC — amplitude control done (R); injection–recovery exempted.

## Response to the first v4 re-review

| item | letter | verdict | evidence |
|---|---|---|---|
| 1 inconsistent numbers | fixed | R | Sect. 4.2, 4.3 now label 2,723/2,724, 179/185, χ² 3.5/3.7. One residual: the "independent re-analysis … 2,724" is the version-2 audit build, not a v4 check (STAT §9). |
| 2 abstract framing; pre-registered combination | fixed | P | "apparent association" opening and −0.45 ± 0.07 restored. But (a) −0.45 ± 0.07 is not reproducible from the table inputs (we get −0.43/−0.44 ± 0.064–0.066); (b) both combinations are common-effect estimates; (c) the post hoc value is still listed first and used in Conclusion 1 as "the combined value". |
| 3 wide binaries | done; not testable | R | Sect. 5: 0 usable companion metallicities; GSP-Phot not used. |
| 4 XP propagation | done as proxy | P | Sect. 5 gives the proxy and calls it a proxy; full wide-sample rerun open. |
| 5 parallel results | stated | R | Sect. 4.3 exploratory sentences with branch name. These reference results that are not reproducible from the paper's own repository branch; acceptable only as labelled exploratory. |

## Contradictions between letter and manuscript (summary)
1. DFBETA top 1%: letter −0.51, manuscript −0.56 (code −0.514).
2. Letter: "Only T6(a) remains pending" for the APOGEE deviation paragraph, but the manuscript still carries TODO markers for T3a (166/183 cause).
3. Letter re-review item 2 says the pre-registered combination is "back in the abstract" as −0.45 ± 0.07; Conclusion 1 still gives only −0.38 ± 0.06.
4. Letter calls the new title [fixed]; the title omits the two conditioning statements that the letter itself (Part 3.1) accepts as the most serious problem.
