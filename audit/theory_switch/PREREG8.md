# Pre-registration 8 (cycle 5): do the |Z| results survive distance and extinction controls?

Written 2026-12-19 ~04:55 UTC, after PREREG7 results were seen, **before any quantity below was computed**. Frozen by commit
on `claude/lsp-theory-prereg` (hash/time in `PREREG8_FREEZE.txt`).

## Why
PREREG7 found amplitudes rising with |Z|, as a real metallicity/age effect predicts. But |Z| = d |sin b| grows with distance d,
and the Gaia LPV classification needs larger amplitudes for fainter, more distant stars, which could produce the same rise.
Near the plane, interstellar extinction also reddens K−W3 and may hide a dust–|Z| relation.

## Set-up
Same samples, outcomes and code as PREREG7 (`z7_test.py` loaders). d = 1/parallax (kpc). Controls added to every model:
log10 d (all outcomes); for Y1 also the survey's extinction column (GALAH ebv, DR19 ebv, APOGEE AK_TARG; linear).
At fixed d, |Z| varies only through |sin b|, so a |Z| slope at fixed d cannot come from the faintness selection.
**Multiple testing: cumulative 24 + 4 = 28 → alpha = 0.05/28, |z| >= 3.13.** Discovery: also p < 0.05, same sign, in at least
two surveys individually.

## Tests and rules (D1–D4 = outcomes Y2, Y3, Y1, Y4)
For each: R_d = slope of the outcome on |Z| with log10 d (and extinction for Y1) controlled; F_d = slope of XP [M/H] on |Z|
with the same controls (first stage, must be <= −3.13 sigma, else "test not possible").
- **SURVIVES** if R_d > 0 at >= 3.13 sigma (the sign predicted by a real metal-poor/old effect).
- **FAILS (selection explains it)** if |R_d| < 1 sigma.
- Otherwise **INCONCLUSIVE**.
Descriptive: the log10 d coefficient of each outcome model (how strong the distance selection is), and IV_d = R_d / F_d.

## Not done
No other distance forms, extinction maps, bins or outcomes; anything else exploratory.
