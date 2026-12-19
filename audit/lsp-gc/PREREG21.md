# Pre-registration, round 21 (written after round 20, before any round-21 computation)

Known: rounds 18–20 (ANN). Previously ANN was available for only 21 APOGEE-field stars because the ANN download covered GC
and GALAH/DR19 ids only; ANN has now been downloaded for APOGEE-table and MC stars (counts only seen: 1,058 MC stars have
ANN). None of the statistics below has been computed. This gives a BLIND replication of the round-18/19 field result in a
third, independent star set (APOGEE field, GALAH duplicates removed).

## H44 Blind replication: LSP stars are more metal-poor on ANN in the APOGEE field sample
ΔZ_ANN = coefficient of the LSP indicator in mh_gspspec_ann ~ M_Ks bins (0.25 mag) + LSP; v4 APOGEE sample (base_cuts,
score ≥ 3, GALAH duplicates removed); bootstrap by star (1,000). Also ΔZ_ASPCAP on the same stars.
- REPLICATES if ΔZ_ANN < 0 at ≥ 2σ. Prediction: ≈ −0.03 to −0.08.
- With this, the "post hoc" label of H42 is lifted for the field part if REPLICATES (independent stars, blind).
## H45 Magellanic Clouds: is the APOGEE amplitude dependence a bias relative to ANN?
MC sample of round 11. y = FE_H − mh_gspspec_ann and y = mh_gspspec_ann, model M_Ks bins + (BP−RP)_0 + log P + galaxy dummy +
log A_puls; bootstrap by star.
- "BIAS (relative to ANN)" if the difference coefficient < 0 at ≥ 3σ and ANN coefficient within 2σ of 0;
  "REAL (both scales)" if ANN coefficient < 0 at ≥ 3σ and the difference within 2σ of 0; otherwise mixed.
## H46 APOGEE field amplitude dependence on ANN
Same model as round 13 (field, no galaxy dummy) with y = mh_gspspec_ann and y = FE − ANN. Same verdict wording as H45.
## Discovery rule
Tests: 38 + 3 = 41 → |z| > 3.23. H44 is the replication that decides the discovery status of H42.
