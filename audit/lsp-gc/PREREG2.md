# Pre-registration, round 2 (written after round 1 results, before any round-2 computation)

Freeze: PREREG2_FREEZE.txt. Round-1 results (results/prereg_results.json) are KNOWN when writing this:
- GC slope d log A_puls/d[Fe/H] falls from +0.61 ± 0.07 (M_RP bins) to +0.18 ± 0.06 with M_Ks bins (V1a) and to
  +0.20 ± 0.09 with intrinsic colour (V2c); field unchanged (−0.18 ± 0.015). Band, He/MP, crowding, selection, range,
  luminosity range: no effect; range test V9 widens the gap (field −0.45, GC +0.72 in −1.3..−0.4).
- In the field, intrinsic colour has no effect at fixed M_Ks (coef ≈ 0); in the GC at fixed M_RP it is +0.46 per mag.
Not known: any combination of K bins with colour or period, anything from APOGEE, anything with ages.

## Common basis for round 2
Both samples binned in absolute K (GC: 0.5-mag bins, min 15; field: 0.25-mag EDGES). Base: δ_GC^K, δ_F, Δ_K = δ_GC^K − δ_F
(≈ +0.36 ± 0.06). R = 1 − Δ_v/Δ_K on the same stars. Verdict rules as PREREG.md §1.

## Discovery rule (applies to any claim from rounds 1–2 and later)
Hypothesis-level tests so far: 10 (round 1) + 4 (round 2) = 14. A result is called a discovery only if
(1) its pre-registered statistic exceeds the Bonferroni level p < 0.05/14 (|z| > 3.19, two-sided), and
(2) it is reproduced, same sign at ≥ 2σ, in an independent sample not used to find it (APOGEE DR17, with GALAH duplicates
removed, for field claims). Everything else is "suggestive" or "not supported".

## Hypotheses
H11 Temperature at fixed K luminosity. V11: both samples, K bins + intrinsic (BP−RP)_0. Main if R ≥ 0.5 and Δ within 2σ.
Prior: PARTIAL (the colour effect in the GC was mostly a luminosity-scale effect).

H12 Period (radius and mass at fixed luminosity). V12: both samples, K bins + log10 P_puls (period of the A_puls
component). Main if R ≥ 0.5 and Δ within 2σ. Descriptive: slope of log P_puls on [Fe/H] at fixed M_Ks in both samples.
Prior: PARTIAL.

H13 Age (field only; APOGEE astroNN ages, nn_age_lowess_correct). APOGEE sample = auditlib.sample.base_cuts on the
stage4 APOGEE table (dedup as make_apogee_from_project.py), DR4 score_lpv ≥ 3, A_puls > 0, GALAH duplicates removed.
- V13a (replication of the field sign): δ_APOGEE < 0 at ≥ 3σ predicted (this is also the independent replication of the
  round-1 field baseline).
- V13b: + log10 age. If the field's negative slope is an age/mass effect, δ rises by ≥ 0.1 and the age coefficient is
  > 0 at ≥ 2σ (older → larger amplitude). Refuted if the age coefficient ≤ 0 or the rise < 0.05.
- V13c: old stars only (age > 8 Gyr, GC-like). H13 predicts δ ≥ 0 there; refuted if δ < 0 at ≥ 2σ.
Caveat written in advance: astroNN ages of cool variable giants are uncertain; a null result here is weak evidence.
Prior: refuted (round-1 [O/Fe] went the wrong way).

H14 Leverage of metal-rich bulge clusters. V14: GC with [Fe/H] ≤ −0.8 only, K bins. If the remaining GC slope comes
from a few metal-rich clusters, δ_GC^K ≤ 0 there. Refuted if δ_GC^K > 0 at ≥ 2σ.
