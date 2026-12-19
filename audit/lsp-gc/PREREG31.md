# Pre-registration, round 31 (written after the round-30 post hoc checks, before any round-31 computation)

Seen already (post hoc, round 30): with flag-clean ANN values (F1 = no digit 2/3 in flags_gspspec_ann) the within-GC LSP
offset is −0.089 ± 0.026 and the field LSP difference on ANN (M_Ks-bin linear model) is −0.046/−0.055/−0.083
(APOGEE/DR19/GALAH). NOT yet computed: the paper's logit β (t_common.beta) on F1 stars.

## H60 Paper's β with flag-clean ANN metallicities
Round-23 machinery (GALAH, DR19, APOGEE field samples; M_Ks 0.25-mag bins; inverse-variance combination), restricted to F1.
- β_ANN,F1 combined: SURVIVES if β/SE ≤ −3; FAILS if |β| < 2 SE; otherwise grey. Prediction: grey or FAILS (the round-30
  post hoc numbers suggest the field difference on clean ANN is comparable to the within-cluster measurement offset).
- Also reported (not tests): β_survey on the same F1 stars (sample effect vs scale effect); F2 version.
## Summary quantity (not a test; its inputs were already seen)
Field minus within-GC offset on F1, inverse-variance field mean minus (−0.089 ± 0.026), SEs in quadrature.
## Discovery rule
Tests: 53 + 1 = 54, Bonferroni |z| > 3.31.
