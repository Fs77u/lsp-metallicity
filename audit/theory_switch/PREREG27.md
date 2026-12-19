# Pre-registration 27 (cycle 23): does controlling the ANN temperature remove the APOGEE sign flip?

Written 2026-12-19 after cycle 22 (APOGEE flip persists in |b| > 5°, ϖ/σ > 5 stars). Hypothesis: ANN [M/H] and ANN T_eff are
estimated together from the same RVS spectrum; for cool, luminous giants a temperature error moves [M/H] too, and amplitude
relates to temperature. The amplitude fits so far had no temperature term. **If the APOGEE flip is a temperature effect, adding
ANN T_eff removes it.** Written before any fit with an ANN-temperature term; frozen by commit (`PREREG27_FREEZE.txt`).

## Model (y23_test.py samples; ANN [M/H]; T_ANN = teff_gspspec_ann from the same ANN files; M_Ks bins; OLS HC1)
- **C1:** APOGEE, log A_LSP ~ bins + ANN [M/H] + T_ANN. "FLIP REMOVED" if the [M/H] slope < 0 with p < 0.05; "FLIP PERSISTS"
  if > 0 with p < 0.05; else "unclear".
- **C2:** APOGEE, log A_puls ~ bins + ANN [M/H] + T_ANN. Same rule.
Cumulative tests 92 + 2 = 94 → |z| >= 3.46 (discovery bar unchanged in practice). C1/C2 verdicts are explanatory (p < 0.05).
Descriptive: same fits for GALAH and DR19 (and the slope of T_ANN), to see whether the temperature term changes them.

## Not done
No other temperature scales; if the flip persists it stays unexplained.
