# Pre-registration, round 20 (written after round 19, before any round-20 computation)

Known: GSP-Spec ANN shows no within-GC LSP offset; field ΔZ on ANN −0.07 (DR19) / −0.12 (GALAH). Amplitude dependence
(metallicity as y on log A_puls at fixed M_Ks, colour, log P): within GC, XP −0.19 ± 0.08, APOGEE −0.32 ± 0.17, GALAH −0.12 ±
0.35, MatisseGauguin +0.07 ± 0.13 (rounds 4–8); field (round 13/exploratory) ASPCAP −0.45, MatisseGauguin −0.48 (APOGEE stars).
Not computed: anything with ANN and log A_puls.

## H43 Is the field "metal-poor giants pulsate more strongly" real? (ANN version)
- V43a within GC: mh_gspspec_ann ~ cluster FE + M_Ks + (BP−RP)_0 + log10 A_puls (A_puls > 0, score ≥ 1, any M_RP;
  code/gcfe.py with coef = log A). A measurement bias predicts b < 0; no bias predicts ≈ 0.
- V43b field: mh_gspspec_ann ~ M_Ks bins + (BP−RP)_0 + log P_puls + log A_puls, for DR19 and GALAH separately
  (bootstrap by star). A real relation predicts b < 0 in both.
Verdict: "REAL (ANN)" if V43a within 2σ of 0 AND V43b < 0 at ≥ 3σ in DR19 and ≥ 2σ in GALAH, AND V43b − V43a < 0 at ≥ 2σ
(using the DR19+GALAH inverse-variance mean); "BIAS-LIKE" if V43a < 0 at ≥ 2σ and within 2σ of V43b; otherwise grey.
## Discovery rule
Tests: 37 + 1 = 38 → |z| > 3.21. A discovery claim ("field LPV pulsation amplitude rises toward low metallicity on a scale
without within-cluster amplitude dependence") requires the REAL verdict with the DR19 field b at |z| > 3.21 and GALAH ≥ 2σ.
