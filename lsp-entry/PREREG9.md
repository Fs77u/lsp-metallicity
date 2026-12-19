# PREREG9 — round 8: is the opposite sign in fast (granulation-like) variability, or only in slow variability?

Written 2026-12-19 after PREREG8 R14 in GALAH (−0.045 ± 0.008 at fixed mass, log g, Teff) and before any number below was computed
or any of its light curves were downloaded. Frozen by sha256 + time in PREREG9_FREEZE.txt. K becomes 23 (adds R16, R17);
discovery level |z| > 3.06.

## Idea
sigma_G mixes all time scales over 5.5 years. Kepler's granulation lives at hours to a few days for these gravities. Gaia observes a
star twice within ~2 hours (the two fields of view) and again after ~6 hours on a scan, so pairs of epochs closer than 0.5 d measure
fast variability, while the rest measures slow variability.

## Data: Gaia DR4 epoch G for a random 1,500 of the PREREG8 R14 stars (faint single-looking GALAH giants), fetched after this freeze.
Per star: g_flux_over_error > 20; sigma_fast = 1.4826 MAD of (m_i − m_j)/sqrt(2) over consecutive pairs with dt < 0.5 d, minus the
expected noise in quadrature using the epoch errors (median of sqrt(e_i^2+e_j^2)/sqrt(2)); stars with sigma_fast^2 <= noise^2 get the
value at the noise level and are flagged; sigma_slow = 1.4826 MAD of the residuals of a 30-day running median.
## R16 (MAIN): R14 model with log10 sigma_fast as the outcome. Kepler predicts slope > 0. Rule: slope < 0 with z < −3.06 → "fast
(granulation-like) variability contradicts Kepler"; slope > 0 with z > 3.06 → "fast variability agrees with Kepler; the GALAH sign
comes from slow variability"; otherwise "unclear".
## R17: the same with log10 sigma_slow. Same rule wording for slow variability.
