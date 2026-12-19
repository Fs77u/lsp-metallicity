# Pre-registration 28 (cycle 24): ANN temperature control in the untouched Gaia-only sample

Written 2026-12-19 after cycle 23, where (descriptively) holding ANN T_eff fixed made the ANN [M/H] slope of log A_LSP about 4×
steeper in GALAH and DR19, while in APOGEE it removed the LSP sign flip. **Before any fit with a T_ANN term on the Gaia-only
sample** (the cycle-21 sample, a25_test.py; T_ANN = teff_gspspec_ann already fetched in inputs/gaiaonly_ann.parquet).
Frozen by commit (`PREREG28_FREEZE.txt`).
- **D1:** log A_LSP ~ bins + ANN [M/H] + T_ANN/1000. "STEEPER WITH T CONTROL" if the [M/H] slope is more negative than the
  cycle-21 A2 slope (−0.454) by more than 2 combined se (se's added in quadrature, treated as independent — conservative only
  approximately), and the slope itself <= −3.47σ.
- **D2:** log A_puls ~ bins + ANN [M/H] + T_ANN/1000. "NEGATIVE" if <= −3.47σ; "NOT SEEN" if |z| < 1; else inconclusive.
Cumulative 94 + 2 = 96 → |z| >= 3.47. Single sample: replication only.
Caveat stated in advance: ANN [M/H] and T_eff errors may be correlated; a steeper slope with T held fixed can arise from that.
