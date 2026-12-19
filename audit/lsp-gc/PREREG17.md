# Pre-registration, round 17 (written after round 16, before any round-17 computation)

Known: within GCs, Gaia DR4 GSP-Spec reads LSP-dominated stars low: −0.11 ± 0.06 (round 15, 523 stars) and −0.14 ± 0.06 on
the 445 stars that also have XP, where XP shows −0.04 ± 0.04 (round 16). Coverage checked (counts only): all 549 GC stars
with mh_gspspec have rvs_spec_sig_to_noise, mh_gspspec_calib and teff_gspspec. No statistic below has been computed.

Base model (as round 15): y ~ cluster fixed effects + M_Ks + (BP−RP)_0 + LSP; cluster bootstrap (1,000); clusters ≥ 2 stars.
To avoid hunting in subsets, quality enters as an INTERACTION on the full sample, plus one fixed split each.

## H37 The RVS low reading of LSP stars is a low-S/N / poor-fit artefact
- V37a: + log10(S/N_RVS) and LSP × (log10 S/N − median). H37 predicts the interaction > 0 (the offset shrinks at high S/N)
  at ≥ 2σ. Fixed split: S/N above the median; H37 predicts |LSP coef| < 0.05 there.
- V37b: GSP-Spec flag quality: "good" = flags characters 1–13 all in {0,1}. LSP × bad interaction; H37 predicts the offset
  is concentrated in bad-flag stars (interaction < 0 at ≥ 2σ).
## H38 The RVS low reading is tied to the spectroscopic temperature (LSP stars fitted too cool)
- V38a: y = teff_gspspec; LSP coefficient. H38 predicts < 0 (LSP stars fitted cooler than non-LSP at fixed colour) at ≥ 2σ.
- V38b: mh_gspspec with teff_gspspec added; H38 predicts |LSP coef| shrinks by ≥ 50% relative to the same stars without it.
## H39 The calibrated GSP-Spec values behave the same (calibration is not the cause)
- V39: y = mh_gspspec_calib; predicted LSP coef within 1σ of the uncalibrated value on the same stars (descriptive check).
## Verdicts
H37 SUPPORTED if V37a interaction > 0 at ≥ 2σ OR V37b interaction < 0 at ≥ 2σ, and the high-quality split's |coef| < 0.05;
REFUTED if the high-S/N split's coefficient ≤ −0.10 (the offset is as large at high quality). H38 SUPPORTED if V38a and
V38b both as predicted; REFUTED if V38a ≥ 0. Low power declared: expected σ ≈ 0.06–0.09.
## Discovery rule
Tests: 32 + 3 = 35 → |z| > 3.19. None of these is a discovery claim; they characterise the RVS reading.
