# Pre-registration 24 (cycle 20): the kinematic test (cycle 10) redone with Gaia RVS ANN [M/H]

Written 2026-12-19 ~05:57 UTC, after cycle 19 (ANN dust slope −0.128 ± 0.037, about one fifth of XP). **Before any quantity
below was computed.** Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG24_FREEZE.txt`; the commit time is
binding, not the time written here).

## Why
Cycle 10 found that K−W4 rises with peculiar velocity V_pec at fixed distance and latitude (+0.038 ± 0.008 per 100 km/s,
+4.95σ). That "reduced form" involves no metallicity readout at all. With XP as the metallicity, the implied dust slope
(IV = reduced form / first stage) was −0.37, about 0.63 of the XP OLS slope. Cycle 19 shows the ANN OLS slope is only −0.13.
If the kinematic IV computed with ANN is much larger than the ANN OLS slope, then either something other than metallicity
that tracks kinematics (age, mass) drives dust, or the ANN slope is attenuated. This test does not separate the two; it says
whether the kinematic dust gradient is larger than what ANN metallicity can explain.

## Model (fixed; as r14_test.py R1, plus ANN from y23_test.py)
O-rich stars with K−W4, ANN [M/H] finite, V_pec < 5 (per 100 km/s), controls T_eff, extinction, log d, |sin b|; M_Ks 0.25-mag
bins; OLS HC1; three surveys combined by inverse variance.
- **Z1 reduced form:** K−W4 on V_pec (+ controls), on the ANN-covered O-rich stars. "REAL" if combined z >= +3.44 and 2 surveys
  p < 0.05 positive.
- **Z2 IV minus OLS, ANN scale:** per survey D = (R / F_ANN) − O_ANN, where F_ANN = ANN [M/H] on V_pec (+ controls) and O_ANN =
  K−W4 on ANN [M/H] + T_eff + extinction (same stars). Standard error from 300 bootstrap resamples of stars within the survey;
  combined by inverse variance over surveys with first-stage |t| > 5. "KINEMATIC GRADIENT EXCEEDS ANN-[M/H] PREDICTION" if
  combined D <= −3.44 sigma; "CONSISTENT" if |z| < 2; otherwise inconclusive.
Cumulative tests 84 + 2 = 86 → |z| >= 3.44 (two-sided Bonferroni 0.05).

## Descriptive (not tests)
IV on the ANN scale and on the XP scale for the same stars; IV/O ratios; exploratory fit K−W4 ~ V_pec + ANN + controls
(labelled exploratory).

## Not done
No other velocity definitions or samples.
