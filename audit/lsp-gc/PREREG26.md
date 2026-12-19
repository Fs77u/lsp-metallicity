# Pre-registration, round 26 (written after round 25, before any round-26 computation)

Known: FE_ASPCAP − ANN depends on log A_puls (≈ −0.39 to −0.45, rounds 21–22) and, among LSP stars, on log A_LSP (−0.29,
round 25). A practical correction for the paper would remove this.

## H51 A two-term amplitude correction calibrated on one APOGEE sample removes the effect in an independent APOGEE sample
Calibration (APOGEE field sample of round 21, A_puls > 0 or LSP-only): FE − ANN = a + b1·log10(max(A_puls, 0.003)) +
b2·[A_puls = 0] + b3·log10(max(A_LSP, 0.003)) + b4·[no LSP] + c·(BP−RP)_0 ; OLS.
Correction: FE_corr = FE − (b1·log A_puls' + b2·I0 + b3·log A_LSP' + b4·I_noLSP), i.e. the amplitude terms only.
Validation (never used in calibration): (i) the 1,025-star round-22 sample; (ii) the MC sample of round 11.
In each validation sample, regress FE_corr − ANN on log A_puls with (BP−RP)_0 + log P (round-22 model; + galaxy dummy for MC).
- WORKS if |coefficient| < 0.1 and within 2σ of 0 in both. FAILS if still < −0.2 at ≥ 3σ in either.
Also reported: the paper's β with FE_corr for APOGEE (descriptive).
## Discovery rule
Tests: 45 + 1 = 46. Not a discovery claim; a calibration for use.
