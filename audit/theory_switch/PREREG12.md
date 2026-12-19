# Pre-registration 12 (cycle 8): out-of-sample replication of the 12-µm result, and 22 µm

Written 2026-12-19 ~04:52 UTC, after cycle 7, **before any quantity below was computed and before the AllWISE data are
fetched**. Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG12_FREEZE.txt`).

## Why
All K−W3 results so far use the 天文 library WISE table, which covers only the Gaia-RV subset (~1/3 of each sample). Stars
outside that subset have never been used in a dust test, so they are an independent replication sample. W4 (22 µm) sees the
dust continuum, where photospheric molecular bands in W3 (SiO 8 µm) play no role.

## Data (fixed)
AllWISE photometry from the Gaia archive: gaiadr3.allwise_best_neighbour joined to gaiadr1.allwise_original_valid, by DR3
source_id (GALAH gaiadr3_source_id, DR19 sid, APOGEE GAIAEDR3_SOURCE_ID). Quality: for W3 (W4), ph_qual character in {A, B}
and cc_flags character '0' for that band. Colours: K_s from each sample's own 2MASS column (GALAH ks_m, DR19 k_mag, APOGEE K)
minus W3 or W4 (mpro). Samples, XP [M/H], M_Ks bins, T_eff (linear) and extinction column as before; OLS HC1; combination
over the three surveys.
"New stars" = stars whose source_id is NOT in the 天文 WISE table subset used in cycles 1–7.

## Tests and rules
**Multiple testing: cumulative 48 + 4 = 52 → |z| >= 3.30.** Discovery: also p < 0.05, same sign, in at least two surveys.
- **O1 Replication (new stars, K−W3):** slope on [M/H] (+bins, T_eff, extinction). "REPLICATED" if <= −3.30 sigma;
  "NOT REPLICATED" if |z| < 1; else inconclusive.
- **O2 22 µm (all stars with good W4):** slope of K−W4 on [M/H], same controls. "DUST CONTINUUM SHOWS IT" if <= −3.30 sigma;
  "absent" if |z| < 1; else inconclusive.
- **O3 Amplitude dependence (new stars, K−W3):** E ~ bins + [M/H] + T_eff + ext + lA + [M/H]×lA, lA = log10 A_tot centred at
  the cycle-3 pooled median (−1.459 is NOT assumed; the median is recomputed on the new stars). "DUST-LIKE" if the interaction
  <= −3.30 sigma.
- **O4 Least-variable third (new stars, K−W3):** tercile edges of log10 A_tot from the new stars; slope on [M/H] in the lowest
  tercile. "PHOTOSPHERIC PART PRESENT" if <= −3.30 sigma.

## Not done
No other bands, quality cuts or subsets; anything else exploratory.
