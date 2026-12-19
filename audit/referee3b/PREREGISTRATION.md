# Pre-registration: checks requested by the second external referee report of 2026-12-19 (verdict "reject")

Written before any of the S1–S7 numbers below was computed, except where stated. Samples as in `audit/referee3`
(APOGEE DR17 2,724; GALAH DR4 1,399; SDSS-V DR19 new stars without quality flags 3,112; globular-cluster member table
`results/stage2_massloss/gc_lpv_members.csv`; APOGEE visit table `results/stage5_visits/visits_with_brightness.csv.gz`).

## S1. Paired comparison of APOGEE and XP slopes on the same stars (referee point 1)
APOGEE stars that also have an XP (XGBoost) metallicity. 2,000 bootstrap resamples of stars; in each, fit β with APOGEE [Fe/H]
and β with XP [M/H] (same luminosity bins) and record the difference. Report the difference, its bootstrap SE and a two-sided p.
Descriptive: the same by tercile of the dominant amplitude.
Rule: |diff|/SE ≥ 3 → "XP and APOGEE slopes differ on the same stars"; < 2 → "consistent"; otherwise grey.
(The paper treats XP as biased for LSP stars by +0.02 dex and uses the spectroscopic surveys for the headline; a significant
difference would confirm, not contradict, that choice, but the "consistent at 1σ" wording must then be withdrawn.)

## S2. APOGEE stars without an XP metallicity, and influential points (referee point 1)
(a) Descriptive comparison of stars with and without XP metallicity: Teff, J−Ks, M_Ks, A_K, score_lpv, LSP fraction, dominant
amplitude. β for the stars without XP alone, and for the stars with XP alone (APOGEE [Fe/H]).
(b) Full APOGEE sample: DFBETA of the [Fe/H] coefficient for each star (one-step approximation); refit without the 1% of stars
with the largest |DFBETA|.
Rule for (b): β after removal < 0 at ≥ 2σ → "not driven by a few influential stars"; otherwise "influential-point sensitive".

## S3. Globular clusters with [Fe/H] ≤ −1.5 (referee point 2)
Not blind: the within-cluster XP offset for this subset was computed in 2026-12-16 (results/stage5_oc/gc_bias.json:
δ = −0.063 ± 0.073, 74 stars, 15 clusters) but not reported in the paper. It will be reported. New, descriptive:
within-cluster d[M/H]_XP/dlog A_dom for LSP and non-LSP variables in this subset (cluster fixed effects, cluster bootstrap);
XP-vs-Harris slope for clusters below and above −1.5.

## S4. Carbon stars (referee point 4)
Remove (i) DR4 `chemical_type` = C, and (ii) for APOGEE also stars with C/O > 0.8, where C/O = 0.55 × 10^([C/Fe] − [O/Fe]).
Refit β in each survey (where the column exists) and combined; globular clusters (score ≥ 3) without `chemical_type` = C.
Rule: combined β stays < 0 at ≥ 3σ and moves by < 1σ → "carbon stars do not drive the effect"; otherwise "carbon-sensitive".

## S5. score_lpv classes (referee point 4)
Field: β for score_lpv = 4 alone and = 3 alone in each survey and combined. APOGEE: β for score_lpv = 2 (stars with a period),
and LSP fraction for score_lpv = 1 with and without period (descriptive; the base sample uses score ≥ 3).
Globular clusters: β for score = 4 alone, = 3 alone, = 2 alone (cluster bootstrap). Report median BP−RP, G and [Fe/H] per class.
Descriptive, no rule.

## S6. Phase coverage of APOGEE visits (referee point 3)
For stars with ≥ 3 visits: phase coverage Δφ = (visit time span)/P_LSP for LSP stars and span/P_dom for others.
(a) β (APOGEE, pre-registered model) for stars with ≥ 3 visits and Δφ > 0.5.
(b) For LSP stars, the mean LSP-phase brightness offset of the visits (dG_lsp), unweighted; expected metallicity bias from phase
selection = (+0.10 dex/mag, measured visit slope) × mean dG_lsp.
Rule (a): β < 0 at ≥ 2σ → "multi-visit result not due to single-phase sampling"; otherwise grey.
Rule (b): |expected bias| < 0.005 dex → "phase selection negligible"; > 0.02 dex → "phase selection matters"; otherwise grey.

## S7. Centring of the amplitude-bias scenario of Table 1 (referee point 6)
Repeat the "linear in log A, centred" scenario with (i) centring at the group mean instead of the median, and (ii) a common
reference amplitude for both groups (the median log A of all stars). Descriptive.

## S8. Consistency audit of figures, tables and text against the current manuscript (descriptive).

Heavy checks requested by the referee (epoch GSP-Spec, ASPCAP re-analysis of visit spectra, alternative 3D dust maps,
Magellanic depth smearing and harmonic-ratio injection, independent mass indicators) are not part of this pre-registration.
