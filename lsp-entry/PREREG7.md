# PREREG7 — round 6: are close binaries behind "metal-poor giants vary more"?

Written 2026-12-19 after PREREG5 R7 (dwarfs: slope +0.072 ± 0.004, the opposite sign of the giants, so not a generic Gaia
measurement effect) and PREREG6 R9/R10 in GALAH (faint giants at fixed log g, Teff: −0.076 ± 0.008; +BP−RP −0.087 ± 0.009), and
before any number below was computed. Frozen by sha256 + time in PREREG7_FREEZE.txt. K becomes 19; discovery level |z| > 3.00.

## Idea
Close binaries are more common among metal-poor stars (APOGEE RV variability, Badenes et al. 2018; Moe et al. 2019). A giant in a
close binary can vary through ellipsoidal shape, and its Gaia photometry can scatter more. If this drives the giant relation, removing
stars that look like binaries in Gaia astrometry and spectroscopy should take most of it away.

## Data: DR4 gaia_source ruwe, rv_renormalised_gof, rv_nb_transits for the GALAH giants (fetched after this freeze).
"Single-looking" = ruwe < 1.2 AND rv_nb_transits >= 10 AND rv_renormalised_gof < 4. "RV-variable" = rv_nb_transits >= 10 AND
rv_renormalised_gof > 4 (the DR3-style criterion).

## R11 (MAIN): the PREREG6 R9 model (faint giants −3.5 <= M_Ks < −2.5, + log g + Teff) on single-looking stars only.
Rules: slope < 0 with z < −3.00 and |slope| >= 0.5 × |R9 slope| (0.038) → "not explained by close binaries";
|z| < 1 → "explained by close binaries"; else gray.
## R12 (descriptive, sign predicted): logit P(RV-variable) on [Fe/H] + M_Ks bins in the same faint giants (expected negative).
## R13: R11 for the luminous giants (M_Ks < −4.5, R2 model) on single-looking stars. Rule as R11 with the R2 slope (0.109).
