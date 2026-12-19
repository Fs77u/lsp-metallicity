# Pre-registration 30 (cycle 26): is the APOGEE flip confined to the brightest stars (RVS / ANN behaviour for bright giants)?

Written 2026-12-19 after cycle 25 (ASPCAP-cut selection rejected). The APOGEE DR17 main sample targets brighter stars than
SDSS-V DR19 "new" stars and GALAH; very bright, cool giants may be handled differently by the RVS ANN pipeline (strong TiO,
near the bright end). **Hypothesis: the positive ANN slope of log A_puls in APOGEE comes from the bright half.**
Before any split fit; frozen by commit (`PREREG30_FREEZE.txt`).
## Model (APOGEE sample, ANN [M/H] + T_ANN/1000 as in c27_test.py, M_Ks bins, OLS HC1)
Split at the median phot_g_mean_mag of the APOGEE stars used in the log A_puls fit (bright = G below the median).
- **G1:** log A_puls on ANN in the faint half. "FLIP CONFINED TO BRIGHT" if the faint-half slope is <= 0 (not positive at
  p < 0.05) AND G2 > 0 at p < 0.05; "FLIP IN BOTH" if both halves > 0 at p < 0.05; else "unclear".
- **G2:** interaction ANN × bright on all APOGEE stars (two-sided; cumulative 98 + 2 = 100 → |z| >= 3.48).
Descriptive: same for log A_LSP.
