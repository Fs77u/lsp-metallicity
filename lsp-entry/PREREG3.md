# PREREG3 — round 2: replication in independent all-sky giants (Gaia XP metallicities) and catalogue-free variability

Written 2026-12-19 ~04:40 UTC, after the PREREG1 results (E2 GALAH: beta_IPW = −0.64 ± 0.14; E1 beta_cond = −0.25 ± 0.08) and
before any number below was computed or any XP-sample data were downloaded. Frozen by sha256 + time in PREREG3_FREEZE.txt.

## Why
E2 says the GALAH effect survives the entry correction, and gets steeper. A result from one survey with one metallicity scale is not
enough. The user's rule for a "discovery": pass a pre-registered criterion at a significance corrected for the number of hypotheses,
and reproduce in independent data. This round supplies the independent data.

## Multiple-testing family (fixed now)
Every pre-registered test with a verdict rule in this folder counts: PREREG1 E2; PREREG2 C1, C2, C3 (ASAS-SN) and C1, C2, C3 (Gaia
epoch); PREREG3 R1, R2, R3 → K = 10. Discovery level: two-sided p < 0.05/10 = 0.005 (|z| > 2.81) in the discovery sample AND
the same sign at one-sided p < 0.05 (z beyond 1.645) in an independent sample. Later rounds add to K.

## Replication sample X (independent of GALAH)
Gaia archive: external.xgboost_table1 (Andrae+2023 XP [M/H], teff, logg) joined to gaiadr4.gaia_source (parallax, sigma_G inputs),
2MASS Ks through gaiadr3.tmass_psc_xsc_best_neighbour + gaiadr1.tmass_original_valid, DR4 LPV catalogue for entry and Fourier models.
Cuts: teff_xgboost 3200–4500, logg_xgboost < 2, DR4 parallax/error > 5, M_Ks = Ks + 5 log10(plx/100) < −4.5 (no extinction
correction available here; A_Ks is small for most such stars, stated as a limit), 8 < G < 14 (GALAH-like), not within 12° of the
LMC or 7° of the SMC, not in the GALAH universe. If the sample exceeds 300,000 stars a random subset of 300,000 is used
(random_index ordering), decided before any outcome is seen. FE = mh_xgboost.

## Tests
- R1 (replication of E2): exactly the PREREG1 E1/E2 code on X (entry score>=3, IPW floor 0.05, bootstrap 100 because X is large).
  Prediction: beta_IPW < 0. Replication if z < −1.645. Also report B0a, B0b, E1 on X.
- R2 (catalogue-free variability, all giants, no catalogue at all): OLS of log10 sigma_G on FE + M_Ks bins + G + G^2 + log10 n.
  Discovery sample GALAH universe, replication X. Prediction (lsp-theory thread: metal-poor giants have larger LSP and pulsation
  amplitudes): slope < 0. Rule: GALAH |z| > 2.81 and X z < −1.645 → "metal-poor giants are more variable, catalogue-free".
  SE: heteroscedasticity-robust (HC1).
- R3 (catalogue completeness at fixed variability): E1 beta_cond on X. Prediction from GALAH: negative (at the same sigma_G,
  metal-rich giants are catalogued less often). Rule as above (GALAH z = −3.07 already passes |z|>2.81 → needs X z < −1.645).
All three are reported whatever comes out. No new cuts after seeing results; anything else is exploratory.
