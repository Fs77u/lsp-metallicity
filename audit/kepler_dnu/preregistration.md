# Pre-registration: Kepler asteroseismic-mass test with Δν (referee point 8)

Written 2026-12-19 before any LSP regression on Δν-based masses was run.
Only data availability was inspected beforehand: of the 1,367 APOKASC giants
with log L > 2.6 used in Sect. 6 of the paper, 979 have `APOKASC3_DELTA_NU`
(LowNmax stars mostly lack it), 698 have `APOKASC3_MASS`, 733 have
`APOKASC3_F_DELTA_NU`. No LSP flags were looked at for this subsample.

## Question
The paper quotes β_[M/H] = −2.9 ± 0.9 when log L, log Teff and a ν_max-only
mass M_sg ∝ ν_max L Teff^−3.5 are all in the logistic model. The referee calls
this a multicollinearity runaway. Does β stabilise near the main value
(−0.36 ± 0.12) when the mass is built from Δν as well, and how collinear is the
design?

## Data
APOKASC catalogue v7.4.0 (Zenodo 10.5281/zenodo.13308665), APOGEE DR17
`DR17_M_H_COR`, `DR17_TEFF_COR`; L from 2MASS K + EDR3 parallax (ϖ/σ > 5) +
BC_K(Teff) exactly as in `scripts/stage3_pawlak/04_apokasc_mass.py`; LSP flag
= Gaia DR4 LPV (any score) with any period passing FPR Eq. 10, re-fetched with
`03_fetch_apokasc_lpv.py`. Non-LPVs count as non-LSP (as in the paper).

## Masses
- **M_seis (primary)**: M = (ν_max/3076)^3 (Δν/(135.146 f_Δν))^−4 (Teff/5772)^1.5,
  f_Δν = `APOKASC3_F_DELTA_NU` where > 0, else 1. Uses no luminosity; Teff power 1.5.
- M_dnuL: M = (Δν/(135.146 f_Δν))^2 R^3, R from L and Teff (R ∝ L^0.5 Teff^−2).
- M_ak3: `APOKASC3_MASS` (published calibrated mass; fewer stars).
- M_sg: the original ν_max mass (re-run on the same subsample to separate a
  sample change from a mass-definition change).

## Models (logit P(LSP))
m0: mh + logL + logL²
m1: mh + logM + logL + logL²
m2: mh + logL + logL² + logT          (no mass)
m3: mh + logM + logL + logL² + logT   (full; the paper's −2.9 model)
logL is centred at 2.9 before squaring. Samples: (S1, primary) all giants
log L > 2.6 with Δν; (S2) DR4 LPVs only, log L > 2.6.

## Diagnostics reported
VIF of every regressor (unweighted design and Fisher-weighted design),
condition number κ of the column-equilibrated design including the intercept
(Belsley), correlation of the mh and logT/logM coefficient estimates.

## Verdict rule (S1, M_seis, model m3)
- **Stable**: |β − (−0.36)| ≤ 2√(se² + 0.12²) AND se ≤ 0.6 AND VIF(mh) < 5.
- **Runaway confirmed**: β more than 2σ (combined as above) from −0.36, OR
  se > 0.6 with VIF ≥ 10 for any of mh/logT/logM, OR κ ≥ 30.
- **Uninformative**: se > 0.8 (cannot tell −0.36 from 0 or from −2.9) — takes
  precedence over "stable".
Secondary (attribution): if β(m2) differs from β(m0) by more than 2 se(m2), the
shift is attributed to the temperature term rather than to the mass term.

Consequence fixed in advance: unless the verdict is "stable", the −2.9 value
is removed from the paper as evidence and the Kepler test is described as
non-diagnostic, with the VIF/κ numbers given.
