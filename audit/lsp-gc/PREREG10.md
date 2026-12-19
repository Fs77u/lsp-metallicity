# Pre-registration, round 10 (written after round 9, before any round-10 computation)

Known from round 9 (results/round9_results.json; stars residualised on M_Ks bins and colour):
- DR19 stars: own (H-band) −0.37/−0.39, XP −0.31, Gaia DR4 GSP-Spec −0.04. APOGEE stars: own −0.49, XP −0.43, GSP-Spec −0.08.
- GALAH stars: own −0.07/−0.09, XP −0.24, GSP-Spec −0.10 (no attenuation of GSP-Spec in GALAH: factor 1.40).
- Pattern: metallicities on the APOGEE scale (ASPCAP; XP-XGBoost, which is trained on APOGEE) give strongly negative
  slopes; independent scales (GALAH optical, Gaia RVS GSP-Spec, cluster catalogue values) give slopes near zero.
Availability (counts only): 51 GALAH h03 stars are also in the APOGEE table; 4,495 Magellanic-Cloud LPVs are in it.

## H27 The field anticorrelation between pulsation amplitude and metallicity exists only on the APOGEE metallicity scale
- V27a (same stars, two spectrographs): GALAH ∩ APOGEE stars with A_puls > 0 and both [Fe/H] (APOGEE FE_H_FLAG = 0,
  GALAH flag_fe_h = 0). Slope of log A_puls on each [Fe/H], residualised on M_Ks (linear, few stars) and (BP−RP)_0;
  paired bootstrap. H27 predicts slope_APOGEE − slope_GALAH ≤ −0.15. Low power declared in advance.
- V27b (same GC stars, two spectrographs): within-GC b with APOGEE FE_H vs with GSP-Spec, on stars having both; paired
  cluster bootstrap. H27 predicts b_APOGEE − b_GSP < 0. Low power declared.
- V27c (Magellanic Clouds, APOGEE): MC LPVs with APOGEE quality cuts as auditlib base_cuts except parallax (M_Ks from
  distance moduli 18.48 LMC, 18.96 SMC; SMC = RA < 40°), DR4 score_lpv ≥ 3, A_puls > 0. Regression of APOGEE [Fe/H] on
  log10 A_puls with galaxy fixed effect, M_Ks (0.25-mag bins) and (BP−RP)_0 (E(B−V) from AK_TARG/0.36); bootstrap by star.
  H27 predicts b_MC < 0 at ≥ 3σ with |b_MC| comparable to b_req of APOGEE (−0.46) (≥ 0.2). A real age–metallicity effect
  can also give b_MC < 0, so V27c alone cannot separate bias from a real effect (declared). XP for the same stars:
  descriptive.
## Discovery rule
Hypothesis-level tests: 22 + 1 = 23 → Bonferroni |z| > 3.32. Declared in advance: H27 cannot reach "discovery" in this
round, because the only high-powered test (V27c) is ambiguous and the independent paired tests (V27a, V27b) are small.
Its best possible verdict here is "suggestive".
