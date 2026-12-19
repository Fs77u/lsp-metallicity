# Pre-registration, round 13: what is the amplitude-dependent APOGEE metallicity offset?
Written after round 12, before any round-13 computation. Freeze: PREREG13_FREEZE.txt.

Correction found while writing: the Bonferroni thresholds used in rounds 2–12 were too strict (e.g. 3.33 for 25 tests;
the correct two-sided value is 3.09). No verdict changes (all were stricter than needed). From now on: the correct value,
0.05/29 two-sided → |z| > 3.13, plus independent replication.

Known before writing (disclosed): MC APOGEE b = −0.35 (LMC+SMC, M_Ks bins + colour + log P); adding ASPCAP Teff, log g made
it −0.41 (exploratory) — so the H30b mediation prediction below is not blind. v4 visit test (results/stage5_visits/
visit_test.json, read before writing): within a star, visit [M/H] rises by +0.10 ± 0.02 dex per mag of fading (LSP stars,
592 stars) and ASPCAP Teff falls by −178 ± 20 K per mag; time-averaged offset from this response D = +0.007 ± 0.002 dex.
Not computed by anyone: per-element amplitude slopes; FE − GSP-Spec difference regressions; star-level visit scatter vs
amplitude. APOGEE has no microturbulence column in the available table and astroNN abundances are not available locally
(data.sdss.org was unreachable earlier) → those two are "not computed", stated now.

Common model: y ~ M_Ks bins (0.25 mag) + (BP−RP)_0 + log10 P_puls + log10 A_puls; A_puls > 0; bootstrap by star (1,000).
Samples: APOGEE DR17 field (round-2 sample, GALAH duplicates removed; primary), APOGEE DR17 Magellanic Clouds (round-10/11
sample, + galaxy dummy; replication), SDSS-V DR19 no-flag field (independent stars, newer pipeline), GALAH DR4 (control).

## H30 Element pattern (global atmosphere/scale effect vs Fe-line specific)
y = [X/H] = [X/Fe] + [Fe/H] for X = Mg, Si, Ca, O, C (element flag = 0), plus y = M_H. Coefficient b_X on log A_puls.
- "GLOBAL" if in BOTH the field and the MC, b_Mg, b_Si, b_O and b_Ca all have the same sign as b_Fe and lie within
  0.5–1.5 × b_Fe. "FE-SPECIFIC" if b_X < 0.5 b_Fe (in absolute value) for at least three of Mg, Si, Ca, O in both samples.
  Otherwise "mixed". Prior: GLOBAL. (Ti excluded: flag = 0 for only 14%.)
## H30b Atmospheric parameters
- y = ASPCAP TEFF and y = LOGG. Prediction: TEFF coefficient < 0 (cooler for larger amplitude at fixed colour) at ≥ 3σ in
  field and MC. Mediation: adding TEFF and LOGG as covariates shrinks |b_Fe| by ≥ 50% → "Teff/logg-mediated"; otherwise
  "not mediated". Prior (not blind): not mediated.
## H31 Pulsation phase
Visit table (results/stage5_visits/visits_with_brightness.csv.gz). Per star with ≥ 4 visits: s_mh = SD of visit mh_v.
- V31a: log10 s_mh ~ log10 amp (LSP and control stars separately, + log10 Nvisits); prediction: positive at ≥ 3σ.
- V31b: the time-averaged phase offset D (from visit_test.json) compared with the cross-star offset expected for one
  dex in amplitude (|b_Fe| of the APOGEE field). Phase is "NOT the cause" if |D| < 0.2 |b_Fe|. Prior: not the cause.
## H32 Size of the offset relative to an independent scale (the main test)
y = [Fe/H]_survey − mh_gspspec (Gaia DR4 RVS). True metallicity cancels; noise in GSP-Spec does not bias a slope on log A.
- Primary: APOGEE DR17 field. Replication: DR19 (independent stars and pipeline version) and MC DR17. Control: GALAH.
- Predictions: b_DR17 ≤ −0.2 and b_DR19 ≤ −0.15, both < 0 at ≥ 3σ; |b_GALAH| < 0.1.
- DISCOVERY if b_DR17 < 0 at |z| > 3.13, b_DR19 < 0 at ≥ 2σ, and the GALAH control passes. Worded as: "APOGEE/ASPCAP
  metallicities of LPVs read low by b dex per dex of pulsation amplitude relative to Gaia RVS, in DR17 and DR19".
  Caveat: GSP-Spec could carry its own amplitude dependence; the within-GC GSP-Spec test (+0.07 ± 0.13, round 8) and the
  GALAH control constrain this but do not exclude it.
- V32 field size (descriptive): typical offset between a star at A_puls = 0.01 and 0.1 mag = b (dex).
