# Pre-registration, round 18 (written after round 17, before any round-18 computation)

Known: within GCs, GSP-Spec (MatisseGauguin, DR4 RVS) reads LSP stars low: −0.11 ± 0.06 (523 stars, 77 clusters), not
removed by S/N, flags, Teff or calibration (round 17). XP shows −0.03 ± 0.04. Coverage (counts only): Gaia DR4 GSP-Spec ANN
(mh_gspspec_ann, a neural-network analysis of the same RVS spectra) exists for 563 GC sample stars. Field values not looked at.

## H40 The RVS low reading of LSP stars is a property of the spectra (seen by a second RVS pipeline), not of one pipeline
Model exactly as round 15 (GC members, not ellipsoidal, score_lpv ≥ 1, any M_RP, finite M_Ks and (BP−RP)_0; clusters ≥ 2
stars; y ~ cluster fixed effects + M_Ks + (BP−RP)_0 + LSP indicator; cluster bootstrap 1,000).
- V40a: y = mh_gspspec_ann (all stars with it).
- V40b: same stars as round 15 with both pipelines: ANN, MatisseGauguin, and ANN − MatisseGauguin as y.
- V40c (field consequence, descriptive): round-14 ΔZ (LSP − non-LSP at fixed M_Ks, three surveys combined) with
  mh_gspspec_ann as y.
Verdicts: "SPECTRA" if V40a < 0 at ≥ 2σ and the V40b difference within 2σ of 0; "PIPELINE" if V40a within 2σ of 0 and the
V40b difference > 0 at ≥ 2σ; otherwise "undetermined". Prior: undetermined.
## Discovery rule
Tests: 35 + 1 = 36 → |z| > 3.20. Not a discovery claim.
