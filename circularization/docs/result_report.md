# Result: circularization cut-off vs metallicity (Gaia DR4) — pre-registered test

**Verdict: STOP (not enough power) and GREY (the two metallicity systems disagree).**
The pre-registered test cannot decide between H1 (gamma = -0.07 to -0.18) and H0
(gamma = 0) with the published DR4 eccentricities.  The main reason is a property of the
catalogue, found while doing the test: short-period SB1 eccentricities carry noise
of sigma_e ~ 0.05-0.07, so the pre-registered definition "circular = e < 0.05" calls
most truly circular orbits eccentric.

## Pre-registered result (`scripts/02_analysis.py`, `results/main_result.json`)

| system | N | gamma (bootstrap sigma) | gamma_fake | gamma_corr 95% |
|---|---|---|---|---|
| A GSP-Spec (relaxed DR4 flags, deviation 1) | 10,066 | -0.139 (0.069) | +0.005 | [-0.27, -0.02] |
| B XGBoost | 74,731 | +0.121 (0.040) | -0.000 | [+0.04, +0.20] |

* Stop condition "bootstrap sigma(gamma) > 0.025 in both systems" is met -> **not
  enough power**.  The values are reported for completeness only.
* The two systems give opposite signs (A negative, B positive).
* Robustness (B): thin disc +0.19 (0.05), RUWE<1.4 +0.08 (0.04), parallax>2 mas
  +0.12 (0.05), with G and distance as covariates (see json).  Robustness (A): thin disc
  -0.32 (0.13), RUWE<1.4 -0.17 (0.10), parallax>2 mas -0.24 (0.09), with G/distance -0.10.
* The fitted plateau of circular orbits at short period is only c_hi = 0.28 (A) and
  0.34 (B), instead of ~1: the model is fitting the noise structure of e, not a clean
  circular/eccentric boundary.
* The mass-function covariate fit is void: mass_function is empty for these solutions
  (all NaN in the download).

## Why: the eccentricity noise (`results/fig_circularization.png`)

* Right panel: for 1-8 d orbits, e/sigma_e follows the Rayleigh distribution expected
  for circular orbits plus noise (core), with an extra tail; at 20-40 d it does not.
  So most short-period orbits are consistent with e = 0, but their catalogue e is
  ~0.05-0.10.
* Left/middle: fraction with e < 0.05 peaks at only ~0.35 near 4-6 d and falls toward
  1 d (more RV noise / fewer good epochs at short P), so "circular fraction" mostly
  traces sigma_e, which itself varies with brightness, K and spectral smearing.
* The pre-registered injection test (`03_injection.py`) built per-epoch errors from
  sigma_K and applied the Lucy-Sweeney F test; it gave only ~5% false "eccentric"
  calls, while the real catalogue gives ~65%.  **The bias control therefore did not
  model the catalogue's eccentricity noise**, and gamma_fake ~ 0 is not trustworthy.
  (Deviation 2: the XGBoost injection was stopped after 5 of 10 repetitions; the 5
  values were -0.0019 to +0.0011.)

## Exploratory (not pre-registered): circular = e/sigma_e < 2.5

`scripts/05_explore_significance.py`, `results/explore_significance.json`

| system | N | gamma (sigma) |
|---|---|---|
| A GSP-Spec | 9,976 | +0.066 (0.061) |
| B XGBoost | 73,625 | -0.080 (0.029) |

With a definition that follows the noise, the plateau rises to c_hi ~ 0.6-0.7 and the
signs flip relative to the pre-registered fits.  B (the cleaner metallicity for
binaries) then sits inside the H1 range at 2.8 sigma, but **a result whose sign depends
on the circularity definition is not evidence either way.**

## What would make the test work

1. Re-fit the orbits from the DR4 epoch radial velocities (gaiadr4 epoch RV / RVS
   epoch tables) with one homogeneous eccentric-vs-circular model selection and
   realistic per-epoch errors, so the injection test uses the same machinery.
2. Use the eclipsing subsample (EclipsingSpectroSB1, 97% circular at 1-4 d) as a clean
   check; it is small (1,206 in B) and mostly P < 6 d.
3. Model the e distribution per (P, Teff, [M/H]) bin as Rayleigh core + eccentric
   component instead of a hard threshold, pre-registered anew.
