# Pre-registration 17 (cycle 13): parallax quality, the least variable stars at 22 µm, and the thin disc alone

Written 2026-12-19 ~05:08 UTC, after cycle 12, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG17_FREEZE.txt`).

## Why
(1) Metal-poor stars are on average farther away, with noisier parallaxes and therefore noisier M_Ks bins. (2) If the 22-µm
trend were photospheric it should also appear in the least variable (nearly dust-free) stars. (3) If it came from mixing
thick-disc/halo stars with thin-disc stars, it should vanish inside a thin slab around the plane.

## Set-up
O-rich samples and K−W4 as in PREREG13/16 (DR19 sentinel-K star removed); XP [M/H]; M_Ks bins; T_eff; extinction; OLS HC1;
three-survey combination. **Multiple testing: cumulative 63 + 3 = 66 → |z| >= 3.38.** Discovery: also p < 0.05, same sign,
in >= 2 surveys.

## Tests and rules
- **T1 precise parallaxes:** parallax/error >= 10 (GALAH parallax/parallax_error, DR19 plx/e_plx, APOGEE parallax_over_error).
  "SURVIVES" if the [M/H] slope <= −3.38 sigma; "fails" if |z| < 1; else inconclusive.
- **T2 least variable third at 22 µm:** lowest tercile of log10 A_tot (edges from the pooled O-rich K−W4 stars). Two-sided:
  "PHOTOSPHERIC/LOW-DUST PART AT 22 µm" if |z| >= 3.38 with negative sign; report the slope as a fraction of the slope in the
  most variable third (descriptive).
- **T3 thin slab:** |Z| < 0.3 kpc (|Z| = |sin b| / parallax as PREREG7). "SURVIVES IN THE THIN DISC" if <= −3.38 sigma.

## Not done
No other thresholds; anything else exploratory.
