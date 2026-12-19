# Pre-registration 20 (cycle 16): a noise- and bias-cancelling estimate — XP instrumented by Gaia RVS [M/H]

Written 2026-12-19 ~05:15 UTC, after cycle 15, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG20_FREEZE.txt`).

## Why
Two metallicity measurements with independent errors can be combined so that random noise does not dilute the slope and a bias
present in only one of them cancels: slope_IV = cov(Y, RVS | controls) / cov(XP, RVS | controls) (two-stage least squares
with RVS as the instrument for XP). An amplitude-dependent bias on the APOGEE system (XP) that does not exist in RVS does not
enter the numerator. Assumption stated in advance: RVS errors are not correlated with dust/amplitude in the same direction as
the APOGEE-system bias (if RVS also reads large-amplitude stars low, the IV slope is still inflated).

## Set-up
All calibrated GSP-Spec [M/H] (gaiadr4.ap_rvs.mh_gspspec_calib, no flag cut — needed for sample size; this is the variant
explored in cycle 15) as the instrument; XP [M/H] as the regressor. Controls: M_Ks bins (+ T_eff and extinction for K−W4).
2SLS by hand: first stage XP ~ controls + RVS; second stage Y ~ controls + XP_hat; standard errors by bootstrap over stars
(300 draws, fixed seed). Combination over GALAH, DR19, APOGEE.
**Multiple testing: cumulative 72 + 3 = 75 → |z| >= 3.41.** Discovery: also p < 0.05, same sign, in >= 2 surveys.

## Tests and rules (V1 K−W4 O-rich; V2 log A_LSP has_LSP; V3 log A_puls A_puls > 0)
First-stage F-statistic must exceed 10 in each survey used (else that survey is dropped and reported).
- "SURVIVES (bias-cancelled)" if the IV slope <= −3.41 sigma; "GONE" if |z| < 1; else inconclusive.
Descriptive: IV slope / OLS-XP slope on the same stars.

## Not done
No other instruments or flag cuts; anything else exploratory.
