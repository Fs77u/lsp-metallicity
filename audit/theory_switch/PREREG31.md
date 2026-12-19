# Pre-registration 31 (cycle 27): RVS spectrum S/N and the ANN slopes in all four samples

Written 2026-12-19 after cycle 26 (APOGEE flip lives in the faint half). **Before rvs_spec_sig_to_noise is fetched for any of
these stars.** Frozen by commit (`PREREG31_FREEZE.txt`).
## Data and model
gaiadr4.gaia_source.rvs_spec_sig_to_noise by source_id for the GALAH, DR19, APOGEE (y23_test.py) and Gaia-only (a25_test.py)
stars. In each sample separately, "high S/N" = rvs_spec_sig_to_noise above that sample's median (among stars in the fit).
Model: log A ~ M_Ks bins + ANN [M/H] + T_ANN/1000 (as in c27/d28), OLS HC1.
- **H1 (APOGEE):** log A_puls, high-S/N half. "FLIP GONE AT HIGH S/N" if the ANN slope is not positive at p < 0.05 AND the
  low-S/N half is positive at p < 0.05; "FLIP AT BOTH" if both halves positive at p < 0.05; else "unclear".
- **H2 (all four samples, high-S/N halves):** log A_LSP, inverse-variance combination of the four ANN slopes. "LSP TREND ON
  HIGH-S/N ANN" if combined z <= −3.49 AND at least 3 of 4 samples negative with p < 0.05.
Cumulative 100 + 2 = 102 → |z| >= 3.49.
Descriptive: low-S/N halves; log A_puls in all samples.
