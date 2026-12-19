# Pre-registration 32 (cycle 28): dust and pulsation amplitude on high-S/N ANN [M/H] in all four samples

Written 2026-12-19 after cycle 27 (LSP amplitude on high-S/N ANN: z −14.1, all four samples). Cycle 19's dust and pulsation
tests used ANN at all S/N, which cycle 27 showed is unreliable at low S/N. **Before any dust or pulsation fit on S/N halves.**
Frozen by commit (`PREREG32_FREEZE.txt`).
## Model
Same four samples, S/N halves and T_ANN as g31_test.py (high S/N = above that sample's median among stars in each fit).
- **I1 dust:** K−W4 (O-rich, as y23_test.py for the surveys; Gaia-only as x22_test.py) ~ M_Ks bins + ANN [M/H] + T_ANN/1000
  (+ extinction for the three surveys; Gaia-only has |b| > 5° and no extinction column). High-S/N halves, inverse-variance
  combination. "DUST TREND ON HIGH-S/N ANN" if combined z <= −3.50 AND >= 2 samples negative with p < 0.05; "NOT SEEN" if
  |z| < 1; else inconclusive.
- **I2 pulsation amplitude:** log A_puls, high-S/N halves combined (the four values were shown descriptively in cycle 27:
  −5.4, −2.9, −0.6, −2.0σ — so this combination is NOT blind; it is recorded as a test for completeness, and its verdict
  cannot be used as a discovery). Same rule.
Cumulative 102 + 2 = 104 → |z| >= 3.50.
Descriptive: low-S/N halves.
