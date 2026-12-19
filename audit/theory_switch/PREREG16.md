# Pre-registration 16 (cycle 12): saturation, blending, and fixed pulsation period

Written 2026-12-19 ~05:00 UTC, after cycle 11, **before any quantity below was computed and before the extra AllWISE quality
columns are fetched**. Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG16_FREEZE.txt`).

## Why (coordinator's checklist)
Bright LPVs can saturate W3/W4 (AllWISE saturation near W3 = 3.8 mag, W4 = −0.4 mag) or be blended with neighbours; and the
dust trend should be checked at fixed pulsation period as well as fixed M_K (period tracks evolutionary stage and mass loss).

## Data
AllWISE extra columns from the Gaia archive (same join as PREREG12): w3sat, w4sat (fraction of saturated pixels), nb (number of
blend components), ext_flg. O-rich samples and K−W4 as in PREREG13; DR19 sentinel-K star removed. P_dom = period of the
largest-amplitude fundamental in the Gaia DR4 Fourier model (from `h4_test.py` components: the larger of A_LSP and A_puls).

## Tests and rules
**Multiple testing: cumulative 60 + 3 = 63 → |z| >= 3.36.** Discovery: also p < 0.05, same sign, in >= 2 surveys.
- **Q1 clean photometry:** keep w4mpro >= −0.4, w4sat == 0, nb == 1, ext_flg == 0. K−W4 on XP [M/H] (+ M_Ks bins, T_eff,
  extinction). "SURVIVES" if <= −3.36 sigma; "fails" if |z| < 1; else inconclusive.
- **Q2 fixed period:** all O-rich stars, add log10 P_dom. Same rule.
- **Q3 fixed period and amplitude, clean photometry:** Q1 sample, add log10 P_dom and log10 A_tot. Same rule.
Descriptive: counts removed by each cut; the log P_dom coefficient.

## Readout share (descriptive, stated now)
From PREREG14 R1: IV/O = 0.63. Its 95% interval (delta method) will be reported; the readout-plus-proxy share is 1 − IV/O.

## Not done
No other thresholds or period definitions; anything else exploratory.
