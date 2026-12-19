# PREREG10 — round 9: GALAH and XP metallicities give opposite raw signs. Which scale is it?

Written 2026-12-19 after the X results: raw catalogue-free slopes are positive in X (R2 X +0.032 ± 0.002; R4 bins +0.04 to +0.09;
also at |b| > 10° and > 20°, exploratory), negative in GALAH (−0.109); with log g, Teff (and mass) controlled both are negative
(R9 X −0.016 ± 0.004; R15 X −0.026 ± 0.004). Before any number below was computed or its data fetched. Frozen in PREREG10_FREEZE.txt.
K becomes 24 (adds R18); discovery level |z| > 3.08.

## R18 (MAIN, diagnostic): the same GALAH stars with both metallicities
Fetch Andrae+2023 mh_xgboost for the GALAH giants. On the stars that have both: run the R2 model (M_Ks < −4.5) and the PREREG4
faint-bin model ([−3.5,−2.5), raw) once with GALAH [Fe/H] and once with XP [M/H].
Rules: if the XP slope is positive (z > 1.645) while the GALAH slope on the same stars is negative (z < −3.08) → "the sign difference
comes from the metallicity scale, not from the stars"; if both have the same sign → "the samples differ, not the scales".
Descriptive: slope of (XP − GALAH) on log10 sigma_G at fixed M_Ks bins, G, n (does the XP–GALAH difference track variability?).
