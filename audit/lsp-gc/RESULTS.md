# lsp-gc results (all rounds pre-registered; freeze records PREREG*_FREEZE.txt; numbers from results/*.json)

Quantity: δ = d log10 A_puls / d[Fe/H] at fixed luminosity (A_puls = largest non-LSP DR4 Fourier amplitude, G band),
GC: v4 T7 sample (284 stars, 88 clusters), cluster bootstrap; field: GALAH 1,103 + DR19 no-flag 2,449 (+ APOGEE 2,109,
GALAH duplicates removed, as independent replication). Baseline: GC +0.61 ± 0.07 (M_RP bins), field −0.18 ± 0.015
(M_Ks bins), Δ = +0.79 ± 0.07.

## Round 1 (PREREG.md, 10 hypotheses)
| variant | GC δ | field δ | Δ | R | verdict |
|---|---|---|---|---|---|
| V1a GC in M_Ks bins | +0.18 ± 0.06 | −0.18 | +0.36 ± 0.06 | 0.54 | PARTIAL |
| V1b field in M_RP bins | +0.61 | −0.11 | +0.72 | 0.08 | not a cause |
| V2a RP amplitude | +0.59 | −0.19 | +0.78 | 0.01 | not a cause |
| V2b BP amplitude | +0.69 | | +0.80 | −0.01 | not a cause (no BP>G>RP ordering) |
| V2c + (BP−RP)_0 | +0.20 ± 0.09 | −0.18 | +0.38 ± 0.09 | 0.51 | PARTIAL |
| V2d RV amplitude | — | | | | not computed (5 GC stars) |
| V3a GC + Tailo tip mass | | | | | not separable (r = 0.95 with [Fe/H]) |
| V3b field + [O/Fe] | | −0.18 → −0.23 | | | refuted (wrong way) |
| V4a GC + cluster M_V | +0.62 | | +0.79 | 0.00 | not a cause |
| V4b drop He-spread GCs | +0.58 | | +0.75 | 0.04 | not a cause |
| V5 distance below K tip | +0.54 | −0.06 | +0.60 | 0.22 | PARTIAL |
| V6 A_puls ≥ 0.02 / 0.05 | +0.53 / +0.39 ± 0.09 | | | ≈0 | selection refuted |
| V7 bias needed for true δ = δ_GC | | | | | no real solution → implausible |
| V8a/b/c crowding, E(B−V), distance | +0.62/+0.63/+0.58 | | | ≈0 | not a cause |
| V9 overlap −1.3..−0.4 | +0.72 ± 0.17 | −0.45 ± 0.04 | +1.17 | −0.48 | not a cause (gap widens) |
| V10 field −5<M_RP<−2 | | −0.10 ± 0.02 | | | refuted |

## Round 2 (PREREG2.md; common K-band basis, Δ_K = +0.36 ± 0.06)
- V11 K + colour: GC +0.06 ± 0.08, field −0.19 → Δ +0.26 ± 0.09 (R 0.28, PARTIAL).
- V12 K + log P: GC +0.12 ± 0.05, field −0.15 → Δ +0.27 ± 0.05 (R 0.26, PARTIAL). dlogP/d[Fe/H]: GC +0.06 ± 0.03, field −0.04.
- V13a APOGEE δ = −0.22 ± 0.03: field sign REPLICATED in an independent survey.
- V13b + log astroNN age: age coef +0.75 ± 0.05 (older → larger amplitude) but δ → −0.43 (r(age,[Fe/H]) = +0.43, odd):
  refuted as stated. V13c age > 8 Gyr: −0.27 ± 0.04 (refuted).
- V14 GC [Fe/H] ≤ −0.8: +0.35 ± 0.11 → not driven by metal-rich bulge clusters.

## Round 3 (PREREG3.md)
- V15a within-GC APOGEE: b = −0.32 ± 0.18 (30 stars, 10 clusters); required −0.46 → INCONCLUSIVE.
- V15b within-GC XP: b = −0.19 ± 0.09 (198 stars, 50 clusters); required −0.34 → INCONCLUSIVE (z = −1.995).
- V17 K + colour + log P: GC +0.07 ± 0.07, field −0.18 ± 0.02 → Δ +0.25 ± 0.07, REFUTED (no unification).

## Round 4 (PREREG4.md)
- V18a within-GC XP, score ≥ 2, any M_RP: b = −0.20 ± 0.08 (z = −2.4, 265 stars, 60 clusters) SUPPORTED.
- V18b APOGEE: −0.32 ± 0.17 (z = −1.9) not replicated by the ≥ 2σ rule. V18c outside 1 r_h: −0.21 ± 0.12 (not robust).
- V18d: XP bias with true slope 0 predicts 100% (GALAH), 65% (DR19), 44% (APOGEE) of the field slopes.

## Round 5 (PREREG5.md)
- V20a open clusters (22 LPVs, own XP − cluster median XP): −0.26 ± 0.20 (same sign, weak).
- V20b GALAH DR4 within GC: −0.12 ± 0.35 (19 stars, 5 clusters). V20c XP score ≥ 1: −0.19 ± 0.08 (332 stars, 65 clusters).
- V20d meta (XP, APOGEE, GALAH): b = −0.21 ± 0.07, z = −3.0, chi2 = 0.54 (consistent) → "suggestive" (discovery needs
  z ≤ −3.26 and an independent ≥ 2σ replication).

## Round 6 (PREREG6.md): one bias b + one true slope δ for GALAH, DR19, APOGEE
δ_field = +0.07 ± 0.03 (equal to δ_GC +0.06 ± 0.08), b_field = −0.42 ± 0.03, but chi2 = 16.1 (1 dof, p = 6e-5) and b_field
is 2.7σ from b_GC → REFUTED by the pre-registered rule. A no-bias model is far worse (chi2 = 156, 2 dof).

## Round 7 (PREREG7.md): cluster LSP-dominance test in M_Ks bins
| | M_Ks bins | M_RP bins (v4 setup) |
|---|---|---|
| no amplitude covariate | −0.13 ± 0.34 | −0.95 ± 0.35 |
| + log A_puls | +0.55 ± 0.39 | +1.03 ± 0.51 |
| + log A_puls + colour | −0.01 ± 0.53 | +0.46 ± 0.65 |
Verdict grey (drop 0.75σ). Note: 12–17% of bootstrap fits fail in M_Ks bins (sparser bins).

## Round 8 (PREREG8.md): Gaia DR4 GSP-Spec within GC (independent spectrograph)
- V25a GSP-Spec: b = +0.07 ± 0.13 (360 stars, 65 clusters) → NOT replicated. V25b good flags: +0.32 ± 0.18.
- V25c epoch scatter: not computed (published for 0 GC sample stars). V25d DR4 GSP-Phot (XP-based): −0.12 ± 0.07.
- V25e meta over XP, APOGEE, GALAH, GSP-Spec: −0.15 ± 0.06 (z = −2.4, chi2 = 3.9) → H18 "suggestive" only.

## Round 9 (PREREG9.md): same field stars, different metallicity scales (slopes at fixed M_Ks and colour)
| stars | own scale | XP (trained on APOGEE) | Gaia DR4 GSP-Spec (RVS) |
|---|---|---|---|
| GALAH (optical) | −0.09 / −0.07 | −0.24 ± 0.03 | −0.10 ± 0.02 |
| DR19 (H band) | −0.37 / −0.39 | −0.31 ± 0.03 | −0.04 ± 0.02 |
| APOGEE (H band) | −0.50 / −0.49 | −0.43 ± 0.03 | −0.08 ± 0.01 |
Verdict "partly / grey" (the XP part of the prediction failed; XP is trained on APOGEE so it is not independent).
Deviation: XP for APOGEE stars taken from the stage4 table (same Andrae+2023 catalogue) because the XP download did not
include APOGEE ids. GSP-Spec does not attenuate the GALAH slope (control factor 1.40).

## Round 10 (PREREG10.md)
- V27a same 29 GALAH∩APOGEE stars: slope on APOGEE −0.08, on GALAH +0.11, difference −0.20 ± 0.08 (z = −2.6).
- V27b GC stars with both APOGEE and GSP-Spec (28): APOGEE −0.40 ± 0.24, GSP +0.16 ± 0.65 (uninformative).
- V27c Magellanic Clouds (APOGEE, 1,301 LPVs): b = −0.31 ± 0.02 (XP −0.27). Ceiling "suggestive" declared in advance.

## Round 11 (PREREG11.md): MC with log P control, LMC primary, SMC replication
| | without log P | with log P | shrink |
|---|---|---|---|
| LMC (1,137) | −0.33 ± 0.02 | −0.36 ± 0.03 (z = −13.6) | −11% (grows) |
| SMC (164) | −0.18 ± 0.05 | −0.23 ± 0.06 (z = −3.5) | −26% (grows) |
Pre-declared discovery rule met (LMC ≤ −3.33σ, shrink < 50%, SMC ≥ 2σ). Disclosure: the pooled MC signal (round 10) was
known when this rule was written; new were the log P control and the LMC/SMC split. Claim, as worded in advance: APOGEE
[Fe/H] of Magellanic-Cloud LPVs falls with pulsation amplitude at fixed luminosity, colour and period. Bias vs physics is
not settled by this test: a real amplitude–metallicity dependence acting on the MC metallicity spread would also give a
negative coefficient (≈ −0.2 if the APOGEE field slope were real).
Exploratory checks (results/explore_mc_checks.json, not pre-registered): + Teff, log g −0.41; + [C/Fe], [O/Fe] −0.33;
clearly O-rich only −0.45; A_puls < 0.05 −0.22, ≥ 0.05 −0.46; M_Ks > −7 −0.57; RP amplitude −0.35; [M/H] −0.40.

## Round 12 (PREREG12.md): the paper's LSP-dominance β with GSP-Spec metallicities (same stars)
| | survey [Fe/H] | GSP-Spec | difference | r(FE, GSP) |
|---|---|---|---|---|
| GALAH (1,397) | −0.27 ± 0.10 | −0.43 ± 0.10 | −0.16 ± 0.10 | 0.58 |
| DR19 (3,090) | −0.52 ± 0.11 | −0.40 ± 0.08 | +0.12 ± 0.07 | 0.74 |
| APOGEE (2,668) | −0.32 ± 0.12 | −0.03 ± 0.05 | +0.29 ± 0.12 | 0.24 |
| combined | −0.37 ± 0.06 | −0.19 ± 0.04 | | |
Verdict SUPPORTED by the rule (DR19+APOGEE change +0.16 ± 0.06, 2.6σ; combined change +0.18). But note: β stays negative
on the independent GSP-Spec scale (−0.19 ± 0.04, 4.5σ), and the APOGEE stars' GSP-Spec values correlate only weakly with
ASPCAP (r = 0.24), so part of the APOGEE change can be dilution.

## Correction to the discovery thresholds
Rounds 2–12 used Bonferroni thresholds that were too strict (e.g. 3.33 for 25 tests; correct two-sided value 3.09). No
verdict changes. From round 13 the correct value is used (31 tests → |z| > 3.15).

## Round 13 (PREREG13.md): what is the amplitude-dependent APOGEE offset?
Model: y ~ M_Ks bins + (BP−RP)_0 + log P_puls + log A_puls (coefficient b per dex of A_puls).
- H30 elements, APOGEE DR17 field (2,109): b(Fe) −0.46, Mg −0.35, Si −0.37, Ca −0.38, O −0.40, C −0.44, [M/H] −0.48,
  [α/M] +0.09 ± 0.01. MC (1,301): Fe −0.34, Mg −0.38, Si −0.33, Ca −0.37, O −0.39, C −0.38, [α/M] −0.03. Ratios to Fe
  0.77–1.16 → **GLOBAL** (all elements move together).
- H30b: ASPCAP Teff −84 ± 11 K (field) and −66 ± 16 K (MC) per dex of A_puls at fixed colour (prediction met); adding Teff
  and log g makes b more negative (−0.56, −0.40) → **not mediated**. Microturbulence and astroNN: not computed (no data).
- H31 visits: star-level SD of visit [M/H] rises with A_puls: control stars +0.42 ± 0.04 (251), LSP stars +0.12 ± 0.06 (362;
  with LSP amplitude +0.11 ± 0.03, 962) → prediction (both ≥ 3σ) not met. The time-averaged phase offset (0.007 dex) is
  < 2% of |b| → **phase is not the cause**. Deviation: the visit table has no amplitude for control stars; A_puls was attached
  via APOGEE_ID → source_id.
- H32 (survey [Fe/H] − GSP-Spec) on log A: APOGEE DR17 field **+0.00 ± 0.05**, DR19 −0.26 ± 0.03, MC −0.17 ± 0.11,
  GALAH +0.05 ± 0.06 → predictions not met, no discovery. Relative to Gaia RVS, APOGEE DR17 shows no amplitude-dependent
  offset; DR19 does.
- Exploratory (results/explore_dilution.json): GSP-Spec of APOGEE-sample stars is very noisy (residual variance 0.50 vs 0.08;
  attenuation 0.12). With metallicity as the dependent variable, ASPCAP and GSP-Spec give the same amplitude dependence in
  APOGEE stars (−0.45 vs −0.48); GALAH −0.21 vs −0.29; DR19 −0.31 vs −0.06.
  **This withdraws the round-9 reading** ("the field trend exists only on the APOGEE scale") for APOGEE DR17 and GALAH: the
  GSP-Spec slopes there were diluted by noise. It survives only for DR19. The round-12 halving of β with GSP-Spec is
  probably the same dilution (APOGEE r(FE, GSP) = 0.24).

## Round 14 (PREREG14.md): LSP–non-LSP metallicity difference ΔZ at fixed M_Ks, metallicity as dependent variable
| | ΔZ survey | ΔZ GSP-Spec | survey − GSP | verdict |
|---|---|---|---|---|
| APOGEE (2,668) | −0.035 ± 0.013 | −0.014 ± 0.028 | −0.022 ± 0.028 | grey |
| DR19 (3,090) | −0.062 ± 0.013 | −0.080 ± 0.016 | +0.018 ± 0.011 | not a relative survey bias |
| GALAH (1,397) | −0.078 ± 0.029 | −0.127 ± 0.030 | +0.050 ± 0.027 | not a relative survey bias |
| combined | −0.051 ± 0.009 | **−0.075 ± 0.013 (5.8σ)** | +0.017 ± 0.009 | not a relative survey bias |
With log A_puls as covariate: GSP ΔZ −0.049 (APOGEE), −0.101 (DR19), −0.142 (GALAH).

## Round 15 (PREREG15.md): within-GC LSP offset on GSP-Spec (true metallicity equal)
LSP coefficient −0.11 ± 0.06 (523 stars, 77 clusters; 95% interval −0.23 to +0.01) → formally "no common bias detected",
but the interval does not exclude the field value (−0.075); the central value is even larger. With log A: −0.09 ± 0.09;
good flags: −0.08 ± 0.08. So a bias of Gaia RVS against LSP stars of the size of the field signal is NOT excluded, and the
round-14 confirmation is not decisive. Descriptive (not pre-registered) mean of within-GC LSP offsets over v4 XP
(+0.02 ± 0.04), v4 APOGEE (−0.03 ± 0.06) and GSP-Spec (−0.11 ± 0.06): −0.02 ± 0.03 (samples differ).

## Round 16 (PREREG16.md): within-GC LSP offset, XP vs GSP-Spec
- XP (score ≥ 1): −0.025 ± 0.038 (479 stars, 77 clusters).
- Same 445 stars: GSP-Spec −0.142 ± 0.062, XP −0.036 ± 0.038, GSP − XP −0.106 ± 0.064.
- GSP-Spec on the v4-like subset (score ≥ 3, M_RP < −2): −0.128 ± 0.074.
Verdict "undetermined" by the rule (difference 1.7σ). Leaning: Gaia RVS reads LSP stars low within clusters by about as
much as the field LSP–non-LSP difference on RVS (−0.075), so the round-14 RVS confirmation is not decisive. XP shows no
within-cluster LSP offset (as in v4), but XP is trained on APOGEE.

## Round 17 (PREREG17.md): within-GC RVS (GSP-Spec) LSP offset vs data quality (523 stars, 77 clusters)
- Median RVS S/N 32; 77% of stars have a non-clean GSP-Spec flag.
- V37a: LSP −0.12 ± 0.06; LSP × log S/N −0.14 ± 0.15 (no shrink with S/N). High-S/N half: **−0.14 ± 0.06** (258 stars);
  low-S/N half −0.07 ± 0.11.
- V37b: LSP × bad-flag interaction −0.00 ± 0.09; good-flag stars −0.08 ± 0.08.
- V38a: LSP stars fitted cooler by GSP-Spec, −68 ± 52 K (1.3σ); V38b: adding teff_gspspec leaves −0.13 ± 0.06 (no mediation).
- V39: calibrated mh_gspspec_calib −0.08 ± 0.06 (uncalibrated −0.11 on the same stars).
Verdicts: H37 (low-S/N / poor-fit artefact) **REFUTED** (the offset is as large at high S/N); H38 (temperature) grey.
Reading: the RVS low reading of LSP stars in clusters is not a quality artefact. If real, it is a property of the RVS spectra
of LSP stars (atmosphere), and it would also affect the field RVS LSP–non-LSP difference (round 14).

## Round 18 (PREREG18.md): second RVS pipeline (GSP-Spec ANN)
- Within-GC LSP offset, ANN: **−0.003 ± 0.043** (539 stars, 78 clusters, 253 LSP).
- Same 518 stars: ANN −0.007 ± 0.041, MatisseGauguin −0.112 ± 0.063, ANN − MG +0.105 ± 0.071 → verdict "undetermined"
  (difference 1.5σ); the low reading is seen only by MatisseGauguin.
- Field ΔZ on ANN (descriptive in this round): DR19 −0.067 ± 0.011 (3,086), GALAH −0.119 ± 0.022 (1,396), APOGEE +0.06 ± 0.24
  (21 stars only), combined −0.078 ± 0.010.

## Round 19 (PREREG19.md): non-MatisseGauguin within-GC LSP offsets and the field discovery test
- Within-GC: GALAH DR4 +0.006 ± 0.082 (45 stars, 9 clusters), APOGEE DR17 −0.009 ± 0.054 (44 stars, 12 clusters), ANN −0.003
  ± 0.043. Meta **−0.003 ± 0.031** (95% −0.065 to +0.058; chi2 0.02) → H41 **NO OFFSET** (excludes the field ANN value −0.078).
- H42: field ΔZ on ANN, DR19 z = −6.0, GALAH z = −5.5 (threshold 3.20 for 37 tests) → discovery rule met, labelled
  **post hoc for the field part** (the field numbers were computed in round 18 before the rule was written; the within-
  cluster part was blind).
Reading: on Gaia RVS spectra analysed by the ANN pipeline — which shows no LSP offset inside clusters, where the true
metallicity is fixed — LSP-dominated field giants are 0.07–0.12 dex more metal-poor than other LPVs of the same luminosity,
in two independent star sets. A bias common to all spectroscopy is constrained to > −0.065 dex (95%) by the cluster meta.

## Round 20 (PREREG20.md): amplitude dependence on GSP-Spec ANN
- Within GC: b(log A_puls) = +0.13 ± 0.09 (376 stars, 68 clusters).
- Field (M_Ks bins + colour + log P): DR19 +0.005 ± 0.024 (2,442), GALAH −0.16 ± 0.06 (1,097); mean −0.016 ± 0.023.
- Verdict **grey**; no discovery. On ANN, DR19 stars show no amplitude–metallicity relation (ASPCAP gave −0.31 for them),
  GALAH stars do. The field statement "metal-poor giants pulsate more strongly" is therefore scale-dependent and not
  established; together with round 13 (ASPCAP and MatisseGauguin agree for APOGEE stars), the evidence is mixed.

## Round 21 (PREREG21.md): ANN for APOGEE-field and MC stars (newly downloaded)
- H44 blind replication of the field LSP signal on ANN, APOGEE field (2,625 stars, 1,240 LSP): ΔZ_ANN **−0.054 ± 0.012
  (4.5σ)** → REPLICATES; ASPCAP on the same stars −0.033 ± 0.013. The "post hoc" label of H42 is lifted: LSP stars are more
  metal-poor on Gaia RVS ANN in three independent star sets (DR19 −0.067 ± 0.011, GALAH −0.119 ± 0.022, APOGEE −0.054 ± 0.012).
- H45 MC (1,060): ANN −0.06 ± 0.05, APOGEE − ANN **−0.17 ± 0.05**, APOGEE −0.23 ± 0.03 → "BIAS (relative to ANN)".
  The round-11 MC result is an APOGEE-vs-RVS scale effect, not a real metallicity trend.
- H46 APOGEE field (2,064): ANN −0.067 ± 0.025, APOGEE − ANN **−0.39 ± 0.02**, APOGEE −0.46 → "mixed" by the rule.
  Note: round 13 (MatisseGauguin) found APOGEE − GSP ≈ 0 for these stars; MatisseGauguin values for them are very noisy.

## Round 22 (PREREG22.md): blind replication in 1,025 APOGEE LPVs never used anywhere (fail parallax/S/N/Teff/logg cuts)
y = FE_H − ANN ~ (BP−RP)_0 + log P + log A_puls: **b = −0.45 ± 0.04 (z = −10.4)**; + Teff −0.50 ± 0.04. ANN alone +0.16 ± 0.04,
APOGEE alone −0.29 ± 0.04. Threshold 3.24 (42 tests) → **DISCOVERY (blind replication)**:
ASPCAP [Fe/H] of LPVs decreases relative to Gaia RVS ANN by ≈ 0.4–0.45 dex per dex of pulsation amplitude (field, MC,
never-used stars). Within clusters (true [Fe/H] fixed) APOGEE −0.32 ± 0.17 and ANN +0.13 ± 0.09, which points to APOGEE as
the scale that moves. Consequence: the field APOGEE/DR19 "metal-poor giants pulsate more strongly" (−0.2 to −0.5) is largely
this measurement effect, and the paper's APOGEE results need it controlled (log A_puls covariate, or ANN metallicities).

## Round 23 (PREREG23.md): the paper's β on the ANN scale (same stars)
| | β survey | β ANN | r(FE, ANN) | λ |
|---|---|---|---|---|
| GALAH (1,396) | −0.27 ± 0.10 | −0.72 ± 0.14 | 0.70 | 0.91 |
| DR19 (3,086) | −0.53 ± 0.11 | −0.71 ± 0.12 | 0.82 | 0.92 |
| APOGEE (2,625) | −0.31 ± 0.12 | −0.58 ± 0.13 | 0.75 | 0.81 |
| combined | −0.37 ± 0.06 | **−0.67 ± 0.08 (8.9σ)** | | |
Verdict **SURVIVES**. APOGEE with log A_puls as covariate: survey −0.63 ± 0.16, ANN −0.49 ± 0.17. (Dilution-corrected values
in the json have the wrong sign convention for λ use and should be ignored: λ < 1 would make β_ANN/λ more negative still.)
Reading: on Gaia RVS ANN, which shows no within-cluster LSP or amplitude offset, the LSP–metallicity slope is about twice the
v4 headline and significant in each survey separately. The ANN scale has a wider metallicity spread at low [Fe/H] in these
samples (not checked further).

## Literature check (after round 22; details in REPORT_ja.md)
Known qualitatively: ASPCAP gives much lower metallicities (up to 2 dex) for long-period extreme O-rich AGB stars
(Schultheis et al. 2020, A&A 642, A81, doi:10.1051/0004-6361/202038327; attributed to hot-dust veiling); hydrostatic
abundance analyses of LPVs are unreliable over the cycle (Lebzelter et al. 2010, A&A 517, A6, doi:10.1051/0004-6361/200913730;
2014, A&A 567, A143, doi:10.1051/0004-6361/201424078). No amplitude/LPV caveat in the DR17 paper (Abdurro'uf et al. 2022,
ApJS 259, 35), the DR17 APOGEE caveats pages, ASPCAP (García Pérez et al. 2016, arXiv:1510.07635) or the DR19 ASPCAP paper
(arXiv:2506.07845). Wording: a known effect for extreme AGB stars, quantified here as a continuous dependence on pulsation
amplitude for ordinary LPVs (A_puls 0.01–0.1 mag).

## Round 24 (PREREG24.md): closing test, same orientation in GC and field
GC (cluster [Fe/H] on log A_puls across clusters, M_Ks bins + colour + log P; 274 stars, 87 clusters): +0.10 ± 0.11.
Field on ANN (DR19 +0.005, GALAH −0.16, APOGEE −0.067): mean −0.039 ± 0.017. GC − field +0.14 ± 0.11 (1.3σ) → **AGREE**.
Reading: on bias-free metallicity scales and a common luminosity basis, clusters and field show the same (near-zero)
amplitude–metallicity relation; the original "reversal" came from the M_RP luminosity scale in clusters and from the
ASPCAP amplitude effect in the field.

## Table 1 analogue on the ANN scale (results/table1_ann.{md,csv,json}; code/make_table_ann.py)
| Sample | N (LSP) | β survey [Fe/H] (same stars) | β ANN | β ANN + log A_puls | β ANN, Teff > 3500 K | status |
|---|---|---|---|---|---|---|
| APOGEE DR17 (GALAH duplicates removed) | 2625 (1240) | -0.31 ± 0.12 | -0.58 ± 0.13 | -0.49 ± 0.17 (N=2064) | -0.61 ± 0.15 (N=2364) | beta_ANN: pre-registered in lsp-gc PREREG23 (combined SURVIVES rule; written after ANN ΔZ results were known); other columns exploratory |
| GALAH DR4 | 1396 (688) | -0.27 ± 0.10 | -0.72 ± 0.14 | -0.86 ± 0.17 (N=1100) | -0.71 ± 0.14 (N=1267) | as above |
| DR19 new, no flags (GALAH duplicates removed) | 3086 (1434) | -0.53 ± 0.11 | -0.71 ± 0.12 | -0.87 ± 0.15 (N=2442) | -1.03 ± 0.16 (N=1980) | as above |
| DR19 new, flag_bad and fe_h_flags applied | 2907 (1359) | -0.78 ± 0.13 | -0.81 ± 0.14 | -0.93 ± 0.18 (N=2293) | -1.22 ± 0.19 (N=1862) | exploratory (not in the combination, as in v4) |
| Combined, inverse-variance | 7107 | -0.37 ± 0.06 | -0.67 ± 0.07 | -0.75 ± 0.09 | -0.78 ± 0.09 | |
| Combined, random effects (DerSimonian–Laird) | 7107 | -0.37 ± 0.09 | -0.67 ± 0.07 | -0.74 ± 0.12 | -0.78 ± 0.12 | |
| Heterogeneity (Q, I²) | | Q=3.7, I²=0.45 | Q=0.6, I²=0.00 | Q=3.5, I²=0.42 | Q=4.0, I²=0.50 | |

Duplicates: APOGEE–GALAH and GALAH–DR19 stars counted once, in GALAH (v4 rule). Status: the combined β_ANN test was pre-registered in PREREG23 (after the ANN ΔZ results of rounds 18–21 were known); per-row β_ANN values are part of that test; the + log A_puls, Teff > 3500 K and flagged-DR19 columns are exploratory. Note the survey-scale β values are heterogeneous (I² = 0.45) while the ANN values are not (Q = 0.6, 2 dof). The APOGEE sample here is the project-table rebuild (2,723 before duplicate removal), not the 2,724-star build_fresh sample of v4 Table 1.

## Round 25 (PREREG25.md): LSP amplitude vs metallicity among LSP stars (M_Ks bins + colour + log A_LSP)
| | survey | ANN | survey − ANN |
|---|---|---|---|
| APOGEE (1,240) | −0.37 ± 0.03 | −0.08 ± 0.04 | **−0.29 ± 0.02** |
| DR19 (1,434) | −0.28 ± 0.02 | −0.05 ± 0.02 | **−0.23 ± 0.01** |
| GALAH (688) | −0.27 ± 0.07 | −0.27 ± 0.06 | −0.01 ± 0.05 |
Within GC (ANN, LSP stars, 238 stars, 58 clusters): +0.19 ± 0.12.
Verdict "mixed" by the rule (APOGEE ANN −0.08 is 2.3σ, not within 2σ of 0). Reading: the two H-band ASPCAP surveys under-read
metallicity with LSP amplitude too (12σ and 20σ relative to ANN); GALAH (optical) does not differ from ANN. The ANN slope
itself is small in APOGEE/DR19 stars and −0.27 in GALAH stars (population difference not explained). v4's "amplitude–
metallicity relation among LSP stars" (−0.156 APOGEE) is therefore mostly the ASPCAP effect for APOGEE.

## Round 26 (PREREG26.md): amplitude correction for ASPCAP [Fe/H]
Calibration (APOGEE field, 2,625): FE − ANN = −1.22 − 0.433 log A_puls' − 0.386 [A_puls = 0] − 0.145 log A_LSP' − 0.140 [no LSP]
+ 0.107 (BP−RP)_0 (A' = max(A, 0.003)). Correction removes the amplitude terms.
Validation: never-used APOGEE (1,025): raw −0.45 ± 0.04 → corrected **+0.02 ± 0.05**; MC (1,060): raw −0.21 ± 0.05 → corrected
**+0.27 ± 0.05** (over-corrected). Verdict **partial**: the field calibration transfers to other Milky Way APOGEE LPVs but not to
the Magellanic Clouds, where the effect is about half as strong (MC stars are more luminous and more metal-poor).
APOGEE β with corrected [Fe/H]: −0.31 ± 0.12 → −0.51 ± 0.12 (descriptive).

## Round 27 (PREREG27.md): does luminosity/metallicity dependence explain the weaker MC effect?
Milky Way APOGEE (2,064): log A × M_Ks' +0.049 ± 0.023; log A × Z' (ANN) −0.62 ± 0.06. Predicted effect at the MC medians
(M_Ks −8.37, ANN −0.24): −0.56 ± 0.03, observed MC −0.21 ± 0.05 → **DOES NOT** explain (5.7σ).
Caveat found after the run: ANN enters both the dependent variable (FE − ANN) and the covariate Z', so ANN noise produces a
spurious negative Z' term; the log A × Z' interaction is not interpretable. Also the MC median ANN (−0.24) is higher than the
Milky Way sample's (−0.45), which is unexpected for the LMC/SMC and suggests ANN values of faint MC giants are themselves
biased. The MC/Milky Way difference in the size of the ASPCAP effect remains unexplained.

## Round 28 (PREREG28.md): is ANN biased for faint giants / in the MC?
- V53a: LMC (922): median APOGEE −0.60, ANN −0.21 (G 14.6); SMC (138): APOGEE −0.87, ANN −0.45 (G 14.2). LMC − SMC: APOGEE
  +0.27, ANN +0.24 → the LMC–SMC difference is NOT compressed on ANN, but ANN sits ≈ 0.4 dex above APOGEE in both Clouds
  (APOGEE's LMC value agrees with usual red-giant values of about −0.5 to −0.6).
- V53b (Milky Way, 2,064): G coefficient on FE − ANN +0.019 ± 0.006 (wrong sign for H53); V53c interaction log A × G +0.019 ±
  0.026. Verdict **mixed** (H53 not supported within the Milky Way G range 11.1–14.1; the MC stars are fainter than this range).
Reading: the weaker ASPCAP effect in the MC is not explained by a faintness dependence of ANN that is visible in the Milky Way;
ANN has a large zero-point offset in the MC, so MC results that rely on ANN should be treated with care.

## Round 29 (PREREG29.md, frozen 05:55:35Z) — ASPCAP amplitude effect at matched luminosity
Common range −9.0 < M_Ks < −7.5, model FE − ANN ~ col0 + log P + log A_puls (+ SMC dummy for MC), bootstrap by star.
- Milky Way −0.51 ± 0.05 (494 stars); MC −0.08 ± 0.08 (592). Difference −0.43 ± 0.09 (z −4.7) → **DIFFER** (as predicted).
- 0.5-mag bins: MW −0.89 ± 0.15 / −0.60 ± 0.10 / −0.43 ± 0.05; MC −0.16 ± 0.10 / +0.02 ± 0.17 / −0.22 ± 0.12.
Reading: the weaker effect in the MC is not a luminosity mismatch. The cause stays open (metallicity of the MC stars,
ANN zero point in the MC from round 28, or dust; not separable here).

## Round 30 (PREREG30.md, frozen 05:57:24Z) — referee robustness of the within-GC offsets
Full sample (same as rounds 18–19, new bootstrap seed): ANN −0.003 ± 0.046 (539 stars, 78 clusters), GALAH +0.006 ± 0.090
(45, 9), APOGEE −0.009 ± 0.057 (44, 12), MatisseGauguin −0.111 ± 0.060 (523, 77); meta −0.004 ± 0.033.
- H55 without ω Cen and M54 (57 stars removed): ANN +0.006 ± 0.041, GALAH +0.054 ± 0.072, APOGEE +0.023 ± 0.037, MG −0.092 ±
  0.066; meta +0.020 ± 0.026. All moves < 1σ → **supported**.
- H56 v4-like (score_lpv ≥ 3, M_GRP < −2): ANN −0.040 ± 0.044 (316, 63), GALAH +0.043 ± 0.128 (22, 6), APOGEE unchanged
  (all 44 already pass), MG −0.128 ± 0.073 (306, 62); meta −0.023 ± 0.034 → **supported** (meta consistent with 0).
- H57 flags_gspspec_ann: F1 (no digit 2/3) ANN **−0.089 ± 0.026** (346 stars, 54 clusters; z −3.4); F2 −0.081 ± 0.030
  (232, 45). Prediction (move < 1σ) **FAILED**: with flag-clean ANN values the LSP stars read ~0.09 dex low inside clusters.
- H59 overlap: ANN∩GALAH 50, ANN∩APOGEE 53, GALAH∩APOGEE 11 (all three 11) of 563/50/55 stars. Joint cluster bootstrap:
  correlations between systems +0.15, −0.18, +0.07; meta SE 0.0326 vs 0.0331 assuming independence (ratio 0.98) →
  **supported** (overlap does not shrink the SE).
- H58 (descriptive) ANN − other, all cool LPVs / Teff_ANN < 3500 K: APOGEE field r 0.71 / 0.31, median +0.07 / +0.17, slope
  on log A_puls +0.44 / +0.87; DR19 r 0.81 / 0.49, +0.05 / +0.15, +0.37 / +0.61; GALAH r 0.72 / 0.19, +0.03 / −0.32,
  +0.04 / +0.38; XP r 0.84 / 0.25, +0.03 / +0.10, +0.30 / +0.66; GC members vs Harris r 0.65, median +0.22 (548 of 563
  have Teff_ANN ≥ 3500 K). ANN agrees with GALAH on the amplitude trend (+0.04) but not with APOGEE/DR19/XP (+0.3 to
  +0.44), as in round 22. Below 3500 K all agreements collapse (r 0.2–0.5).
- Reddening for (BP−RP)_0 and M_Ks in the GC sample: one Harris (2010) E(B−V) per cluster, A_BP − A_RP = 1.34 E(B−V),
  A_RP = 1.83 E(B−V), A_Ks = 0.36 E(B−V) (scripts/stage2_massloss/04_gc_lsp.py lines 126–128 and common.py); no
  differential reddening.

### Post hoc after round 30 (NOT pre-registered; results/explore_r30_flags.json, explore_r30_field_flags.json)
- Stars failing F1 give ANN +0.23 ± 0.11 (170 stars, 41 clusters); they have median Teff_ANN 4,990 K versus 4,100 K for F1
  stars (same M_Ks, same LSP share 46–47%), i.e. ANN failed on them (80% fail digit 7). The round-18 "no offset" was an
  average of −0.09 (clean) and +0.23 (failed fits).
- MatisseGauguin on the same F1 stars −0.079 ± 0.060; adding Teff_ANN as covariate leaves ANN F1 at −0.090 ± 0.024.
- Field ANN LSP difference (round-18 machinery) on F1 stars: APOGEE −0.046 ± 0.011, DR19 −0.055 ± 0.011, GALAH −0.083 ±
  0.020; on F2: −0.040, −0.042, −0.055.
Reading: on flag-clean ANN values the within-cluster offset (−0.09 ± 0.03, where true [Fe/H] is equal) is at least as large
as the field difference (−0.05 to −0.08). The round-19/21 argument that ANN shows a field difference with no measurement
offset therefore does not hold for flag-clean stars: the field ANN difference is consistent with being a measurement offset.
Caveats: digit meanings of the DR4 ANN flag not checked against documentation; GC stars are metal-poor (offset may depend
on [Fe/H]); 54 clusters. This weakens the "independent spectroscopic confirmation" in v4.6–4.7 §5.
- Documentation check (post hoc, 06:10Z): the DR4 GSP-Spec paper (arXiv:2612.03724, App. E, read on arXiv) does not give the
  meaning of each digit of flags_gspspec_ann; it defines its Medium-Quality ANN sample by "flags_gspspec_ann ≠ 9",
  says no post-processing calibration was applied to ANN, recommends the main-table parameters, and gives no cool-star
  caveat for ANN. Digit meanings remain unchecked (DR4 documentation Sect. 16.3.4.5/25.4 not read).

## Round 31 (PREREG31.md, frozen 06:09:31Z) — paper's β with flag-clean ANN
Round-23 machinery restricted to F1 (results/round31_results_F1.json) and F2 (…_F2.json):
- F1: GALAH, DR19 −0.68 ± 0.13 (3,021), APOGEE −0.58 ± 0.14 (2,520); combined ANN **−0.64 ± 0.08 → SURVIVES** (prediction
  grey/FAILS was wrong). Same stars on survey scales −0.32 ± 0.07. F2: ANN −0.52 ± 0.09, survey −0.20 ± 0.07.
- Summary (not a test): field ANN difference on F1 (IVW) −0.055 ± 0.007 minus within-GC F1 offset −0.089 ± 0.026 =
  **+0.034 ± 0.027** (95% −0.019 to +0.088).
Reading: β is a rescaling of the measured LSP–non-LSP metallicity difference (β ≈ ΔZ/σ²_Z), so a constant measurement
offset for LSP stars of −0.09 dex on its own would produce β of about −0.7 with σ_Z ≈ 0.35. β surviving on ANN therefore
does not show that the metallicity difference is real; after subtracting the within-cluster offset of the same flag-clean
ANN values, nothing is left (+0.03 ± 0.03), with the caveat that the offset is measured in metal-poor GC giants.

### Post hoc after round 31 (results/explore_r31_gcF1.json)
- Within-GC ANN F1 offset without ω Cen/M54 −0.077 ± 0.025 (311 stars, 53 clusters); v4-like cuts −0.079 ± 0.028 (208, 44).
- On the same F1 GC stars, GALAH +0.002 ± 0.094 (42, 8) and APOGEE +0.003 ± 0.054 (36, 10): the offset is seen in both
  RVS pipelines (ANN −0.09, MatisseGauguin −0.08) but not, within their larger errors, in GALAH/APOGEE (1.0σ and 1.7σ from
  −0.09). Reading: the within-cluster offset looks like a Gaia RVS property, so RVS-based field results cannot serve as
  independent confirmation; the GALAH/DR19/APOGEE field results stand on their own scales, whose within-cluster offsets
  (±0.05–0.09) are too uncertain to exclude a −0.05 dex measurement offset.
