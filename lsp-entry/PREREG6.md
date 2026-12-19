# PREREG6 — round 5: does Gaia say the opposite of Kepler on granulation and metallicity?

Written 2026-12-19 ~04:50 UTC, after PREREG4/5 numbers in GALAH (catalogue-free sigma_G falls with [Fe/H] in every luminosity bin,
also in the bright half) and after reading Corsaro et al. 2017 (arXiv:1707.07474), Tayar et al. 2019 (1812.04010) and Mallick et al.
2026 (2610.30805): in Kepler red giants a HIGHER metallicity INCREASES the granulation amplitude at fixed log g, Teff and mass.
Before any number below was computed. Frozen by sha256 + time in PREREG6_FREEZE.txt. K becomes 17; discovery level |z| > 2.97.

## Idea
In the faintest giants of our samples (−3.5 <= M_Ks < −2.5, log g ~ 1.5–2.2) LSPs and large pulsations are rare, and the Gaia
sigma_G of a quiet giant should be dominated by granulation and solar-like oscillations (amplitudes of several mmag, above the
~1 mmag noise at G ~ 11–13). Kepler predicts sigma rising with [Fe/H] at fixed log g and Teff. A negative Gaia slope at fixed
spectroscopic log g and Teff would contradict the Kepler scaling (or reveal a Gaia measurement effect, which R7 checks).

## R9 (MAIN): GALAH giants −3.5 <= M_Ks < −2.5, PREREG4 cuts. OLS of log10 sigma_G on [Fe/H] + survey log g + Teff/1000 + G + G^2
+ log10 n_obs + M_Ks bins (0.25 mag), HC1. Prediction from Kepler: slope > 0. Rules: slope < 0 with z < −2.97 AND X (same model,
Andrae logg/teff) z < −1.645 → "Gaia contradicts the Kepler granulation–metallicity scaling (unless R7 says measurement effect)";
slope > 0 with z > 2.97 → "agrees with Kepler"; otherwise "unclear".
## R10: the same with BP−RP added (colour-dependent noise model). Rule as R9.
Interpretation is conditional on R7 (dwarf control). If R7 says "measurement effect likely", R9/R10 are not read physically.
