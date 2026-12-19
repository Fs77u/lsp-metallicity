# Pre-registration 35 (cycle 31): does the kinematic dust gradient survive at fixed pulsation period?

Written 2026-12-19 after cycle 30 and the literature note (Tc-poor vs Tc-rich Miras differ in K−[22] AT FIXED PERIOD). Period
tracks mass/age along the AGB; if the kinematic gradient is just "kinematically hot stars have different periods", holding the
pulsation period fixed removes it. **Before any fit with a period term in a kinematic model.** Frozen (`PREREG35_FREEZE.txt`).
## Model
Kinematic fits exactly as cycle 20 (z24_test.py: three surveys, O-rich, K−W4 ~ bins + V_pec + T_eff + extinction + log d +
|sin b|) and cycle 30 (j34_test.py: Gaia-only, T_ANN instead of T_eff, no extinction), each plus log10 P_puls (stars with a
finite pulsation period).
- **L1:** V_pec coefficient, inverse-variance combined over the four samples. "SURVIVES AT FIXED PERIOD" if combined z >=
  +3.51 AND >= 2 samples positive with p < 0.05; "REMOVED BY PERIOD" if |z| < 1; else "partly".
Cumulative 108 + 1 = 109 → |z| >= 3.51 (rounded up; exact 3.506).
Descriptive: the same fits without the period term on the same stars; the log P_puls coefficient.
