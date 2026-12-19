# PREREG5 — round 4: is "metal-poor giants are more variable" a measurement effect?

Written 2026-12-19 after seeing PREREG4 R4/R5 in GALAH (the slope of log sigma_G on [Fe/H] is negative in every M_Ks bin from
−2.5 to −6.5, −0.033 to −0.13 dex/dex, and becomes −0.30 when Teff and BP−RP are added) and before any number below was computed.
Frozen by sha256 + time in PREREG5_FREEZE.txt. K becomes 15 (adds R7, R8); discovery level |z| > 2.94 (p < 0.05/15).

## Worry
sigma_G is built from the published mean-flux error. For giants with little intrinsic variability it is close to the noise floor,
which can depend on colour and spectrum. The jump of the slope with Teff/colour added looks like collinearity, so a measurement
effect must be excluded before any physical reading.

## R7 (MAIN): control stars where the physics predicts the opposite sign
GALAH DR4 dwarfs: logg > 4.0, 4500 <= Teff <= 6000, flag_sp = 0, flag_fe_h = 0, snr_px_ccd3 >= 30, plx/err > 5, 8 < G < 14, with
DR4 gaia_source (fetched now). Old metal-poor dwarfs are less active, so real variability should rise with [Fe/H] (slope >= 0).
Same OLS as R2 (M_G bins of 0.25 mag instead of M_Ks bins, + G + G^2 + log10 n_obs), HC1.
Rule: dwarf slope < 0 at z < −2.94 → "measurement effect likely" (the giant relation cannot be read physically);
dwarf slope >= 0 or |z| < 2 → "not a generic measurement effect"; else gray.
## R8: brightness split for giants (noise floor matters less for bright stars)
GALAH giants M_Ks < −4.5 (the R2 sample), split at G = 11: slope in G < 11 and in G >= 11. Prediction if physical: negative in both,
not smaller in the bright half. Rule: bright-half z < −2.94 → "present where noise is smallest".
