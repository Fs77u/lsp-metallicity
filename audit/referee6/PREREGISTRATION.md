# Referee round 6 (remaining items of the third external report, v4.13 HANDOFF): pre-registration

Written 2026-12-19 ~07:30 UTC on branch claude/project-thread-24y7x1 (v4.13 merged, 8de12f3), before any of the
quantities below was computed. Items owned by the parallel v4 channel are NOT done here: ASAS-SN dilution, probabilistic
LSP classification (T17), DR19 flag sensitivity (T18). Samples are those of Table 1 / audit/referee5 unless stated:
APOGEE 2,723 (apogee_from_project, base_cuts, score_lpv>=3) and the 2,724 fresh rebuild (build_fresh) as a check;
GALAH 1,399 (h03_sample); DR19 new stars 3,112 flag-free and 2,927 with flags. Fixed M_Ks grid (t_common.EDGES).
Known before writing (not blind): ASPCAP T_eff<3500 K gives a reversed APOGEE slope (+0.87+-0.41) while XP gives -0.68+-0.47
(followup); adding survey T_eff weakens beta (APOGEE -0.36 -> -0.22, GALAH -0.27 -> -0.11).

## U1. Independent temperature indicators
Indicators: (i) (J-Ks)_0 from 2MASS with the sample's A_Ks (A_J/A_Ks = 2.5, i.e. E(J-Ks) = 1.5 A_Ks);
(ii) Andrae+2023 XGBoost T_eff (external.xgboost_table1, from XP spectra; independent of the survey spectra).
(a) For each survey: beta (survey [Fe/H]) with no temperature term, with survey T_eff (linear), with (J-Ks)_0 (linear),
with (J-Ks)_0 cubic, with XGB T_eff (linear); stars lacking an indicator are dropped and the no-temperature beta is recomputed
on the same stars. IVW combination over surveys (DR19 flag-free and with flags both reported).
(b) Cool-star cut by an independent indicator: T_XGB > 3500 K and > 3700 K, and (J-Ks)_0 below the value at which the
APOGEE median ASPCAP T_eff is 3500 K (calibrated once on APOGEE, applied to all). beta in the cool part (<= cut) as well.
(c) LSP minus non-LSP temperature difference at fixed M_Ks bin and [Fe/H] (OLS: T ~ bins + FE + y), for ASPCAP/GALAH/DR19
T_eff, XGB T_eff and (J-Ks)_0, per survey.
Rule (APOGEE and the IVW combination, primary indicator = (J-Ks)_0 linear): "robust to an independent temperature" if
|beta| stays within 25% of the same-star no-temperature value and the 95% interval excludes 0; "temperature confound" if it
falls by more than 50% and the interval includes 0; otherwise "partial". Same rule reported for XGB T_eff.
Reversal below 3500 K: called "ASPCAP artefact" if the cool part selected by an independent indicator has beta <= 0 (APOGEE
[Fe/H]); "real" if beta > 0 at > 2 sigma there; otherwise undecided.
Caveat fixed now: (J-Ks)_0 of M giants depends weakly on [Fe/H] and on TiO/water; XGB T_eff is trained on APOGEE labels, so
it shares the APOGEE scale but not the per-star spectrum.

## U2. Stars without XP and the top-1% DFBETA stars (APOGEE 2,723)
Overlap count between the 166 (or 183 in build_fresh) stars without XP and the 27 stars with the largest |DFBETA| on beta;
hypergeometric p-value against independence. beta with both groups removed.

## U3. Bulge: DR4 (-0.32) vs OGLE (-0.94) on the same stars, and the sign at fixed Delta K
Rebuild the OGLE-III x DR4 bulge match (audit/bulge_band b01/b02; -8<M_K<-5, 4,357 stars in v3). Report:
(a) confusion matrix OGLE-dominant-LSP vs DR4-Eq.10-dominant-LSP; beta on stars where both agree; beta using OGLE periods
with the OGLE amplitude-ratio rule vs DR4 classification restricted to stars whose DR4 longest period is within 10% of
the OGLE LSP period; (b) beta of each classification as a function of LSP period (P_LSP < 1000 d vs >= 1000 d) and of
G magnitude (crowding proxy: two halves); (c) the incidence beta at fixed Delta K (Delta K bins, [M/H] covariate) vs at fixed
M_K, for the bulge and for the field wide sample (stage3_stars.parquet, |b|>10), same code.
Expectation stated now: the factor three is dominated by stars classified LSP-dominant by OGLE but not by DR4 (sparse G
sampling of long periods); the Delta K sign is the 0.62 mag dex^-1 coupling. Descriptive; no pass/fail.

## U4. Boundary and occurrence tests per survey (repeat of T11 and T14 on GALAH and DR19)
Exactly the T11 (distance from the Eq. 10 boundary, clear vs near-boundary LSP stars) and T14 (any-period occurrence,
LSP amplitude, dominance) definitions of audit/referee5/t10_12.py and t13_16.py, applied to GALAH and DR19 (both flag choices).
Descriptive; reported whatever the outcome.

## U5. T9 on the wide sample itself
stage3_stars.parquet (score_lpv>=3 rows as in the paper's wide sample, M_Ks<-3, parallax/error>5). Correct XP [M/H] by
inverting the measured distortions: Z_corr = mean + (XP - mean - gamma*(logA - median logA) - offset*y)/s, for s in {0.77, 0.57},
gamma in {0, -0.23, -0.29}, offset in {0, -0.020}; beta for each. Primary = s 0.77, gamma -0.23, offset -0.020.
Descriptive (no rule): the question is whether the sign survives all combinations.

## U6. Bookkeeping checks
(a) 2,557 vs 2,541 star by star (Fig. 2 sample vs paired sample): list the 16 stars and the reason for each.
(b) GALAH LSP minus non-LSP T_eff difference before temperature matching (the "70% disappears" statement), at fixed M_Ks.

## U7. Globular clusters without the catalogue as denominator
For each cluster of the GC test (Vasiliev & Baumgardt 2021 centres, proper motions and distances; Harris [Fe/H]), all DR4
gaia_source stars within the same radius, G < 16, passing the same proper-motion/parallax membership as
scripts/stage2_massloss/04_gc_lsp.py. Denominator = member giants with M_RP in the same bins as the
GC test, -5.5 < M_RP < -2.5). Outcomes: P(listed LPV score>=3 | member giant), P(LSP-dominant listed LPV | member giant), vs [Fe/H], logistic with
M_RP bins, cluster bootstrap (2000). Also P(LSP-dominant | listed) on the same members (reproduces the GC test).
Rule: "GC result holds without the catalogue denominator" if P(LSP-dominant | giant) has beta < 0 with 95% interval excluding 0;
"does not hold" if the interval includes 0. A true injection-recovery through the DR4 LPV pipeline is not possible (the
pipeline and per-epoch selection are not public); this replaces it.

## U8. Literature and specification checks (no data)
Corsaro et al. 2017, Ardern-Arentsen et al. 2025, Kushwaha et al. 2026: verify existence and content, decide whether to cite.
DOIs of Jonsson 2020, Meszaros 2020, McDonald & Trabucchi 2019, Zhang 2023. DR4 LPV period-search lower frequency limit
against the DR4 documentation.

All U-tests are exploratory relative to the original APOGEE pre-registration; multiple testing is not corrected.
