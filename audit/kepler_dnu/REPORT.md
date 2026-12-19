# Kepler asteroseismic-mass test with Δν (referee point 8)

Pre-registration: `preregistration.md` (commit 229aee7, pushed before any regression on Δν masses).
Script: `run_dnu_test.py` (pre-registered models; `extra` mode = exploratory checks, labelled below).
Outputs: `results_models.csv`, `results_corr.csv`, `main_run.log`, `extra_checks.log`.
Data: APOKASC v7.4.0 (Zenodo 13308665), Gaia DR4 LPV re-fetched (7,842 LPVs in the Kepler pixels, 770 APOKASC matches).

## Pre-registered result (S1: all giants log L > 2.6 with Δν; 979 stars, 57 LSP)

| model | mass | β_[M/H] | VIF(mh) | VIF(logT) | VIF(logM) |
|---|---|---|---|---|---|
| m0 mh+L | – | +0.17 ± 0.53 | 1.11 | – | – |
| m1 +logM | M_seis (ν_max, Δν, Teff^1.5) | +0.16 ± 0.53 | 1.11 | – | 1.02 |
| m2 +logT | – | −3.62 ± 0.91 | 1.77 | 2.05 | – |
| **m3 +logM+logT** | **M_seis** | **−3.62 ± 0.92** | **1.80** | **2.10** | **1.04** |
| m3 | M_dnuL (Δν + L) | −2.22 ± 1.21 | 2.20 | 2.79 | 1.44 |
| m3 | M_sg (paper, ν_max only) | −1.29 ± 1.43 | 2.62 | 3.46 | 1.93 |

Same models on the paper's full sample (S0, 1,367 stars, 112 LSP, ν_max-only mass) reproduce the paper:
m0 −0.46 ± 0.35, m2 −4.12 ± 0.64, m3 −2.87 ± 0.90.
LPVs only (S2, 258 stars, 57 LSP), M_seis: m0 −0.76 ± 0.69, m3 −2.94 ± 0.93.
APOKASC3_MASS (S3) has only 3 LSP stars: no test.

Condition number of the column-equilibrated design with intercept (Belsley, as pre-registered): 3.8 (m1), 591 (m2), 625 (m3).
The large values appear only when log Teff enters and come from log Teff (≈3.59 ± 0.02) being nearly parallel to the intercept column
(non-essential collinearity, which does not affect β_[M/H]). With centred columns κ = 2.3 / 3.2 / 3.3 (exploratory).

**Verdict by the pre-registered rule: "runaway confirmed".** β(m3) = −3.62 ± 0.92 lies 3.5σ from −0.36, and κ ≥ 30
(although only through the intercept). Secondary rule: β(m2) − β(m0) = −3.8, more than 2 se, so **the shift is attributed to the
temperature term, not to the mass term.** Pre-registered consequence: the −2.9 value is removed from the paper as evidence and the
Kepler test is described as non-diagnostic.

## What this means (diagnosis differs from the referee's)
- It is **not multicollinearity in the usual sense**: all VIFs ≤ 2.1 with the Δν mass, and the Δν mass is uncorrelated with [M/H]
  (r = 0.08) and with log Teff (0.11). The Δν mass itself has no measurable effect on the LSP rate (b = +0.23 ± 0.40 in m1, +0.37 ± 0.65 in m3)
  and does not change β at all (m2 → m3).
- The ν_max-only mass of the paper "worked" (b = −6.5) because it carries L·Teff^−3.5; it correlates 0.90 with the Δν+L mass and only 0.03
  with the pure seismic mass. Its apparent mass effect was mostly temperature.
- The whole jump comes from adding ASPCAP Teff. In the Kepler field the LSP stars are 117 ± 20 K cooler than other giants at the same
  [M/H] and L (exploratory), almost all LSPs have Teff < 3860 K (47 of 57 in the coolest quartile), and metal-poor giants are hotter at
  fixed L (r = −0.36). Without Teff, β is consistent with zero in this field (+0.17 ± 0.53; −0.46 ± 0.35 in the full sample); with Teff, β
  becomes −3.6. The same jump appears when only stars with Teff < 3900 K are used (−1.26 ± 0.84 → −3.67 ± 1.02; exploratory), so it is not
  only quasi-separation at the hot end.
- A coefficient of −3.6 (odds ×37 per dex) is ten times the main estimate and inconsistent with the APOGEE main sample with Teff
  (−0.22 ± 0.16). We regard it as an artefact of conditioning on a noisy, metallicity-correlated spectroscopic temperature in a small
  sample (57 LSP stars), not as evidence for the metallicity effect.

## Caveats (exploratory)
- Δν at ν_max < 1 μHz is hard to measure and the scaling relations are not calibrated there. The seismic radius scatters by 0.156 dex
  around the Gaia radius; the formal error of log M_seis is 0.12 dex against a spread of 0.26 dex (reliability ≈ 0.8). A real mass
  effect could be diluted but not removed.
- 388 of the 1,367 stars (mostly the LowNmax class, the most luminous) have no Δν, so S1 has 57 instead of 112 LSP stars.

## Suggested paper text (v3)
"In the *Kepler* field we also tested an asteroseismic mass, using both ν_max and Δν from APOKASC-3 (979 giants with log L > 2.6,
57 with LSPs). This mass has no measurable effect on the LSP fraction (+0.2 ± 0.4) and leaves the metallicity coefficient unchanged.
The coefficient depends instead on whether the spectroscopic temperature is included (+0.2 ± 0.5 without, −3.6 ± 0.9 with; variance
inflation factors ≤ 2.1). Because the LSP stars in this field are ≈120 K cooler than other giants of the same luminosity and the sample
is small, we do not consider this test diagnostic. The value −2.9 ± 0.9 given in v2, obtained with a ν_max-only mass that itself
depends on temperature, should not be read as support."
