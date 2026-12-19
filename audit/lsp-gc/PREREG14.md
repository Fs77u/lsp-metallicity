# Pre-registration, round 14 (written after round 13, before any round-14 computation)

Known: round 13 H32: (survey [Fe/H] − GSP-Spec) does not depend on log A_puls for APOGEE DR17 field stars (+0.00 ± 0.05),
does for DR19 (−0.26 ± 0.03), not for GALAH (+0.05 ± 0.06). Exploratory dilution check (results/explore_dilution.json):
GSP-Spec of APOGEE-sample stars is very noisy (residual variance 0.50 vs 0.08 for ASPCAP; attenuation factor 0.12), so the
round-9 and round-12 GSP-Spec slopes that put metallicity on the x-axis (slope of log A on [M/H], and the LSP logit β) are
diluted; with metallicity as the dependent variable, ASPCAP and GSP-Spec give the same amplitude dependence in APOGEE stars
(−0.45 vs −0.48). The round-9/12 interpretation ("the trend exists only on the APOGEE scale") is therefore withdrawn for
APOGEE DR17; it survives only for DR19.
Not computed by anyone: the LSP–non-LSP metallicity difference measured with metallicity as dependent variable on two
independent scales for the same stars.

## H34 The paper's LSP–metallicity signal is (or is not) a relative ASPCAP/survey bias
Same stars, A_puls not required (all v4 sample stars with both values): y = metallicity, x = LSP-dominance indicator,
M_Ks bins (0.25 mag); ΔZ = coefficient of the indicator (mean metallicity of LSP minus non-LSP stars at fixed M_Ks),
bootstrap by star (1,000), paired for the difference.
- V34a: y = survey [Fe/H] (ΔZ_s) and y = mh_gspspec (ΔZ_g), and y = [Fe/H]_survey − mh_gspspec (ΔZ_d = ΔZ_s − ΔZ_g),
  for APOGEE DR17 (primary), DR19 and GALAH (replications).
- Predictions/verdicts per survey: "bias explains the signal" if ΔZ_d ≤ −0.03 at ≥ 2σ and ΔZ_g within 2σ of 0;
  "signal is not a relative survey bias" if ΔZ_g < 0 at ≥ 2σ and ΔZ_d within 2σ of 0. Otherwise grey.
- Combined verdict over the three surveys (inverse-variance means of ΔZ_g and ΔZ_d).
- V34b (same, with log A_puls added as covariate, stars with A_puls > 0): reported; it shows whether ΔZ survives at fixed
  pulsation amplitude on the independent scale.
Prior: "not a relative survey bias" for APOGEE and GALAH, grey for DR19.
Note: this tests bias RELATIVE to Gaia RVS only; a bias common to ASPCAP, GALAH and GSP-Spec (e.g. from extended
atmospheres) is not tested.
## Discovery rule
Tests: 29 + 1 = 30 → |z| > 3.14 two-sided. H34 is a consequence test for the paper, not a discovery claim.
