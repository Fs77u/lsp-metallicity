# Pre-registration 36 (cycle 32): is the kinematic dust gradient a bulge / inner-Galaxy mixture effect?

Written 2026-12-19 after cycle 31 (gradient survives at fixed period, +5.74σ). Alternative to a mass effect: kinematically hot
stars are more often inner-Galaxy (bulge/bar, inner thick disc) stars with a different formation history; the gradient could
then be a population mixture rather than a smooth effect. No nitrogen abundances are available for a [C/N] mass test.
**Before any fit restricted by Galactocentric radius.** Frozen (`PREREG36_FREEZE.txt`).
## Model
Cycle-31 fits (k35_test.py, period included), restricted to stars with Galactocentric cylindrical radius 6 < R < 11 kpc
(astropy Galactocentric defaults, from the same coordinates/parallaxes used for V_pec).
- **N1:** V_pec coefficient combined over the four samples. "SURVIVES OUTSIDE THE INNER GALAXY" if z >= +3.51 AND >= 2 samples
  positive with p < 0.05; "GONE OUTSIDE THE INNER GALAXY" if |z| < 1; else "partly".
Cumulative 109 + 1 = 110 → |z| >= 3.51.
Descriptive: counts per sample inside/outside the annulus; the same fit for R <= 6 kpc.
