# Pre-registration, round 23 (written after round 22, before any round-23 computation)

Known: ASPCAP [Fe/H] falls relative to ANN by ≈ 0.4 dex per dex of A_puls (round 22, blind). LSP stars are more metal-poor on
ANN (ΔZ −0.054 APOGEE, −0.067 DR19, −0.119 GALAH; rounds 18/21). v4 headline β (combined) −0.37 ± 0.06 (same stars as round 12).
Not computed: the paper's β (t_common.beta logit of LSP dominance on metallicity, M_Ks bins) with ANN metallicities.

## H48 The paper's β survives on the ANN scale
For GALAH, DR19 (no flags) and APOGEE (v4 samples, APOGEE without GALAH duplicates), stars with ANN: β_ANN = t_common.beta
with FE replaced by mh_gspspec_ann; β_survey on the same stars; inverse-variance combination.
Regression dilution: noisy ANN attenuates β. Correction factor per survey λ = cov(FE, ANN)/var(ANN) after M_Ks bins
(assumes survey noise ≪ ANN noise; reported, β_ANN/λ given as "dilution-corrected", descriptive).
- SURVIVES if combined β_ANN < 0 at ≥ 3σ. FAILS if combined β_ANN within 2σ of 0.
- Secondary (APOGEE only, where the round-22 effect lives): β_survey with log A_puls (A_puls > 0) and β_ANN with log A_puls.
## Discovery rule
Tests: 42 + 1 = 43 → |z| > 3.25. Consequence test for the paper.
