# Pre-registration 39 (cycle 35): could parallax errors create the kinematic dust gradient?

Written 2026-12-19 06:18 UTC. Concern: V_pec is computed from 1/parallax; a parallax error inflates V_pec, and faint, distant
stars are detected in W4 (ph_qual A/B) only if dusty, so stars with poor parallaxes could be both "fast" and "dusty" even at
fixed log d. **Before any fit restricted by parallax precision.** Frozen (`PREREG39_FREEZE.txt`).
## Model
Cycle-31 fits (k35_test.py, period included) on stars with parallax_over_error > 10 (GALAH parallax/parallax_error, DR19
plx/e_plx, APOGEE parallax_over_error, Gaia-only parallax_over_error), with log10(parallax_over_error) added as a control.
- **R1:** V_pec coefficient combined over four samples. "NOT A PARALLAX-ERROR EFFECT" if z >= +3.52 and >= 2 samples positive
  at p < 0.05; "PARALLAX-ERROR EFFECT" if |z| < 1; else "partly".
Cumulative 115 + 1 = 116 → |z| >= 3.52.
