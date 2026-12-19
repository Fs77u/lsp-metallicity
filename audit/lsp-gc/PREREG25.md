# Pre-registration, round 25 (written after round 24 and the ANN table, before any round-25 computation)

Known: ASPCAP [Fe/H] falls relative to ANN with the PULSATION amplitude (b ≈ −0.4 to −0.45 per dex). v4: among LSP stars,
measured [M/H] falls with the LSP amplitude (APOGEE −0.156 ± 0.023, XP −0.149) and v4 could not tell bias from physics.
Not computed: the same with ANN, or the APOGEE − ANN difference against the LSP amplitude.

## H50 The LSP-amplitude–metallicity relation among LSP stars is (or is not) the same ASPCAP effect
LSP-dominated stars only; A_LSP = largest Eq.10-region G amplitude (t_common.apuls second value).
Model: y ~ M_Ks bins (0.25 mag) + (BP−RP)_0 + log10 A_LSP; bootstrap by star (1,000).
- APOGEE field (primary): y = FE_H, y = ANN, y = FE_H − ANN. DR19 and GALAH: same with their [Fe/H].
- Within GC (true [Fe/H] fixed): y = ANN with cluster fixed effects (code/gcfe.py, coef = log A_LSP), LSP stars only.
Verdicts: "ASPCAP EFFECT" if APOGEE (FE − ANN) < 0 at ≥ 3σ and ANN coefficient within 2σ of 0; "REAL" if ANN < 0 at ≥ 3σ in
APOGEE and within 2σ of the APOGEE FE coefficient, and the within-GC ANN coefficient within 2σ of 0; otherwise "mixed".
## Discovery rule
Tests: 44 + 1 = 45 → |z| > 3.26.
