# STATISTICAL CONSISTENCY REPORT — lsp-metallicity Version 4

Independent final referee, 19 December 2026. "Computed" = run by this referee (`analysis/code/`, outputs in
`analysis/*.json`) with the repository's own fitting code (`audit/auditlib/logit.py`, `audit/referee5/t_common.py`,
branch `claude/lsp-v4-referee5`, commit 87acdb8) on the shared input tables. "Read" = checked in the text or code only.

## 1. Implementation of the logistic regression (read + computed)
- `auditlib/logit.py`: Newton–Raphson with step halving, no ridge, reports convergence, Hessian condition number and
  quasi-separation; inverse-Hessian covariance; sandwich covariance available. Luminosity bins: fixed 0.25-mag grid from
  M_Ks = −9 (`t_common.EDGES`). This is a correct maximum-likelihood fixed-effects (per-bin intercept) logit.
- Reproduction (computed): APOGEE −0.3592 ± 0.1145 (2,723), GALAH −0.2727 ± 0.1018 (1,399), DR19 flag-free
  −0.5478 ± 0.1052 (3,112), DR19 flag-passing (rebuilt from the flag-free table) −0.7978 ± 0.1266 (2,927). All match
  the paper's Table 1 / Sect. 4.3 to the quoted precision.
- Re-applying Eq. 10 to the DR4 Fourier models reproduces the published LSP labels for 100% of stars in every survey.
- Separation: the GC pre-registered model is quasi-separated (paper says so: 28% bootstrap failures). The A_puls = 0 group
  (≈33% of stars with an LSP, all LSP-dominant by construction; computed) will separate any model with an A_puls
  indicator. Models with both log A_LSP and log A_puls are completely separated (computed; coefficients ~10², SE ~10⁵),
  because the outcome is a deterministic function of the two amplitudes.
- Incidental-parameter issue: with 0.25-mag bins and small samples per bin, fixed-effects logit slopes are slightly biased
  away from zero. Bin width 0.15/0.25/0.5 mag (computed): APOGEE −0.362/−0.359/−0.365, GALAH −0.277/−0.273/−0.285,
  DR19 −0.552/−0.548/−0.540. Not a concern.

## 2. Uncertainties
- **Cluster-robust SEs (computed)**, 10°×10° RA/Dec cells: SE ratio 1.04 (APOGEE), 0.96 (GALAH), 1.09 (DR19 flag-free),
  0.97 (DR19 flag-passing). Spatial correlation at this scale does not change the conclusions. Finer (HEALPix-scale,
  Gaia scan-pattern) clustering was not tested.
- Bootstrap: used for the GC test (cluster bootstrap) and the paired XP–APOGEE difference; appropriate.
- Metallicity errors: SIMEX attenuation (paper: <0.01 at 0.05 dex, ~10% at 0.10 dex) — read, not recomputed. Errors in
  [Fe/H] are not propagated into ΔK in the wide sample; see §4.
- Calibration covariance between surveys: not modelled. All three survey estimates share the Gaia DR4 catalogue selection,
  the Eq. 10 classification, 2MASS photometry and parallaxes; APOGEE and DR19 share the ASPCAP pipeline (different stars).
  Their sampling errors are nearly independent (only 43 + 15 shared stars), but their *systematic* errors are correlated.

## 3. Combining the surveys
**Computed** (`analysis/meta_analysis.json`; DerSimonian–Laird τ², Hartung–Knapp–Sidik–Jonkman 95% CI):

| input set | fixed effect | Q (df 2) | I² | τ | random effect | HKSJ 95% CI |
|---|---|---|---|---|---|---|
| pre-registered DR19 | −0.435 ± 0.064 | 12.0 | 0.83 | 0.25 | −0.47 ± 0.16 | (−1.20, +0.25) |
| flag-free DR19 (post hoc) | −0.385 ± 0.061 | 3.6 | 0.45 | 0.10 | −0.39 ± 0.08 | (−0.75, −0.03) |
| flag-free, de-duplicated | −0.369 ± 0.063 | 3.3 | 0.39 | 0.09 | −0.37 ± 0.08 | (−0.72, −0.02) |
| T_eff > 3500 K, flag-free | −0.485 ± 0.071 | 5.8 | 0.66 | 0.17 | −0.50 ± 0.12 | (−1.02, +0.02) |
| T_eff > 3500 K, pre-reg DR19 | −0.519 ± 0.075 | 14.3 | 0.86 | 0.33 | −0.61 ± 0.21 | (−1.59, +0.38) |

- The paper's pre-registered combination "−0.45 ± 0.07 (χ² = 12.2)" could **not be reproduced** from the Table 1 values:
  with any combination of the quoted APOGEE (−0.36/−0.32, ±0.11/0.12), GALAH (−0.27 ± 0.10) and DR19 (−0.82/−0.80 ± 0.13)
  inputs we get −0.43 to −0.44 ± 0.064–0.066, χ² 11–12.4. The difference is small but the inputs must be stated.
- A common-effect estimate is not defensible for the pre-registered set (I² ≈ 0.8): the three surveys measure different
  quantities in practice (different stars, metallicity scales and selection). With k = 3, τ is poorly determined and
  prediction intervals are uninformative (t with 1 df: −4.3 to +3.3), so even the random-effects interval is optimistic.
- The flag-free choice was made after the flag effect was seen (paper, Sect. 4.3, commit 7e3200e). It moves the
  combination from "consistent with zero under heterogeneity" to "2σ under heterogeneity". The headline should be the
  pre-registered random-effects value with the post hoc value as a sensitivity result.
- "6.9σ, robust" for T_eff > 3500 K (Sect. 4.3) is a common-effect significance; under heterogeneity the interval touches
  zero (−1.02, +0.02).
- Duplicates (43 APOGEE–GALAH, 15 GALAH–DR19) are handled correctly (counted once, in GALAH, per pre-registered rule).
- **Heterogeneity has a candidate explanation (computed, see SELECTION_BIAS_ANALYSIS §3.3):** the survey slopes are ordered
  like the slope of log A_LSP on [Fe/H] in each survey (GALAH −0.05, APOGEE −0.16, DR19 −0.29/−0.34). Survey-specific effects
  with this covariate should be modelled instead of pooling.

## 4. Metallicity–luminosity coupling (ΔK)
ΔK = M_Ks + 6.92 + 0.62 [M/H] contains the measured metallicity.
**Computed** (`survey_reanalysis.json` → `deltaK`):
- Simulation with LSP probability depending only on *true* ΔK (β = 0), observed [Fe/H] as truth, Gaussian errors added to
  [Fe/H] and ΔK recomputed from the noisy value, 100 replicas: spurious β in ΔK bins
  APOGEE −0.01/+0.01/+0.00, GALAH +0.01/−0.03/−0.02, DR19 −0.02/+0.01/+0.02 for σ = 0.05/0.1/0.2 dex (replica SD ≈ 0.1).
  The shared-error coupling does **not** produce a spurious slope of the observed size.
- Same truth fitted in M_Ks bins: APOGEE +0.04 to +0.06, GALAH ≈ 0, DR19 −0.12 to −0.16. If LSP incidence depends only on
  distance from the tip, the M_Ks-binned estimator alone produces up to −0.16 in DR19 (a conversion, not an artefact).
- Observed: APOGEE −0.42/−0.45/−0.46 (ΔK, tip slope −0.4/−0.62/−0.8) vs −0.36 (M_Ks); GALAH −0.30/−0.35/−0.38 vs −0.27;
  DR19 −0.55/−0.54/−0.55 vs −0.55. The luminosity definition changes β by up to ~0.1 in the spectroscopic samples.
- Not done: fixed bolometric luminosity, latent-variable regression, alternative tip calibrations beyond the slope.
- The field (≈ −0.3) vs bulge (+0.24) sign difference of the LSP-amplitude slope at fixed ΔK is not explained by coupling
  in the field samples tested here; the bulge (XP metallicities, crowded fields) was not re-analysed.

## 5. Pulsation-amplitude adjustment
- Read: field GALAH+DR19 −0.45 → −0.69 with log A_puls; clusters −0.99 → +1.00.
- Computed (dominance among stars with an LSP and A_puls > 0): APOGEE −0.33 → −0.53, GALAH −0.35 → −0.35,
  DR19 −0.80 → −1.28.
- Interpretation: A_puls is (a) in the definition of the outcome (Y = 1 iff A_LSP > A_puls) and (b) plausibly a mediator of
  metallicity. Adjusting for it is conditioning on a component of the outcome; the adjusted coefficient is neither a total nor
  a direct effect. The opposite movements in field and clusters follow arithmetically from the opposite signs of
  d log A_puls/d[Fe/H] (field −0.07 to −0.36; clusters +0.61): removing a covariate that is positively correlated with
  [Fe/H] and lowers P(Y) makes β more positive (clusters); one that is negatively correlated makes β more negative (field).
  The paper's statement that the difference "cannot be explained" can be replaced by this explanation; the physical question
  is why pulsation amplitudes rise with metallicity in clusters and fall in the field (mass/age differences are the obvious
  candidate; the parallel exploratory `lsp-gc` work, outside v4, tested several).

## 6. Bulge and Magellanic Clouds (read)
- Bulge 588 common stars: I and G band slopes agree under each luminosity control (fixed M_Ks +0.01 ± 0.05 / +0.05 ± 0.04;
  fixed ΔK +0.15 ± 0.05 / +0.15 ± 0.04). This rules out the band as the cause of the field/bulge difference. It is a null at
  fixed M_Ks and a reversed sign at fixed ΔK — evidence against, not for, the field metallicity sign in this subsample.
  The full-bulge −0.32 (DR4) vs −0.94 (OGLE) factor-of-three is exempted from grading but means the bulge value is
  classification-dependent.
- Magellanic Clouds: expected SMC/LMC odds ≈ 1.18 (paper: 1.1–1.2); observed 0.78 ± 0.12 (Gaia definition) and
  0.79 ± 0.02 (common OGLE algorithm, amplitude covariate), 2.4σ and 6.9σ low; amplitude-corrected 0.92–1.10 (0.95 ± 0.12).
  No variant above ≈1.10 with the common algorithm. The Clouds are free of Gaia catalogue entry and of field spectroscopy;
  they do not support a metallicity effect of the Galactic size. The ratio range 0.5–2.7 across definitions shows that the LSP
  count itself is definition-dependent, which reinforces the classification concern.

## 7. Multiple testing and pre-registration
- About 15 pre-registered tests (counted from Sects. 3.3, 4.2–4.8, App. C and the referee5 addenda) and of order 100 reported
  exploratory variants. No family-wise or false-discovery correction is applied or discussed. Pre-registered outcomes include
  passes (APOGEE narrow 3.1σ, GALAH 2.7σ, DR19, populations, T1 "robust"), greys (visit test, GC with amplitude, temperature
  matching), fails (SkyMapper, MC), "not testable" (wide binaries) and one "supports a bias" (quiet-third test, which the
  paper then argues cannot discriminate). A table of pre-registered tests and outcomes is required (REQUIRED changes A10).
- Post hoc choices that affect headline numbers: flag-free DR19 (headline), exclusion of GSP-Spec 0.9–1.5 mag below tip
  ("we do not use this range"), the choice of Eq. 10 rather than period ratios as "the" definition (pre-registered, fine),
  T_eff matching variants.
- The GC test re-examined data inspected earlier (paper says so).

## 8. Missing data
- 166 APOGEE stars without XP (+0.91 ± 0.46): plausibly a fluctuation (0.8% of random subsets; other surveys negative).
- DR19 flags: P(flagged) depends on [Fe/H] (−3.9 ± 0.3) and on [Fe/H]×LSP (+1.33 ± 0.41) — informative missingness by
  construction; the paper's handling (report both, cannot decide) is right, but then the pre-registered value must stay the
  headline (§3).
- 61 APOGEE stars without A_K dropped (β = −0.33 ± 0.11 with A_K = 0): fine.
- Catalogue non-entry is the dominant missing-data mechanism (85% of GALAH parent giants unclassified; computed) and is MNAR
  with respect to LSP status. See SELECTION_BIAS_ANALYSIS.md §3.1.

## 9. APOGEE reconstruction (item 9)
- Computed: `lsp-theory/inputs/apogee_build.parquet` (built by `make_apogee_from_project.py` from the project's
  `stage4_apogee_stars.parquet` plus DR4 Fourier models) gives 2,723 stars, β = −0.3592 ± 0.1145, identical to Table 1.
- What this establishes: computational reproducibility of the headline fit from the project's own joined table, and that
  the DR4 Fourier models re-fetched in December 2026 give the same labels. It does **not** establish an independent
  reproduction from APOGEE DR17 (same APOGEE side of the join, same cuts code lineage). The pre-registered 2,724-star
  build was made in the version-2 audit (`audit/REPRODUCIBILITY.md` line 30: β = −0.359 ± 0.114) and was not re-run for the
  version-4 tests. The manuscript sentence "an independent re-analysis with a fresh DR4 cross-match gives the same value for
  2,724 stars" should say that this was the version-2 audit build (REQUIRED changes A5).

## 10. Internal number consistency (read)
- DFBETA top 1%: text −0.56 ± 0.12; response letter and `t_apogee.json` −0.51 ± 0.12. **Inconsistent.**
- Pre-registered combined −0.45 ± 0.07: not reproducible from table inputs (−0.43/−0.44); see §3.
- `TODO-T3a` and `TODO-T3-APO` markers remain in `paper/main.tex` (line 122); the 166/183 explanation is marked "to be
  confirmed".
- 2,723/2,724, 179/185, χ² 3.5/3.7: now explained in the text (fixed since the first v4 re-review).
- Abstract: "corresponding to a mean metallicity difference of only 0.04 dex" is grammatically attached to the
  heterogeneity clause.
