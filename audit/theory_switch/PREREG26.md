# Pre-registration 26 (cycle 22): why does the APOGEE sample give the opposite sign on ANN [M/H]?

Written 2026-12-19 after cycle 21. Known: on ANN [M/H], log A_LSP slopes are GALAH −0.092 (−4.1σ), DR19 −0.085 (−3.6σ),
untouched Gaia-only −0.454 (−12.6σ), but APOGEE +0.067 (+2.8σ); log A_puls: APOGEE +0.139 (+5.5σ). The Gaia-only sample was
built with |b| > 5° and parallax_over_error > 5; the APOGEE main sample was not (it has many low-latitude, distant stars where
crowding and extinction affect RVS spectra and the ANN pipeline). **Hypothesis: the APOGEE flip comes from low-latitude /
poor-parallax stars.** Written before any APOGEE subset slope on ANN was computed (only the cycle-19 full-sample numbers above
are known). Frozen by commit (hash/time in `PREREG26_FREEZE.txt`; commit time binding).

## Model (fixed; y23_test.py, APOGEE sample, ANN [M/H], M_Ks bins, OLS HC1)
Cut S = |b| > 5° AND parallax_over_error > 5 (columns b, parallax_over_error of the APOGEE sample table).
- **B1:** log A_LSP on ANN in S. "FLIP REMOVED" if slope < 0 with p < 0.05; "FLIP PERSISTS" if > 0 with p < 0.05; else "unclear".
- **B2:** log A_puls on ANN in S. Same rule.
- **B3:** full APOGEE sample, log A_LSP ~ bins + ANN + notS + ANN×notS (notS = not in S); the interaction coefficient, two-sided.
  "SUBSET DIFFERS" if |z| >= 3.46.
Cumulative tests 89 + 3 = 92 → |z| >= 3.46 for anything called a discovery; B1/B2 verdicts are explanatory (p < 0.05).
Descriptive: sizes of S and not-S; the same B1/B2 fits for GALAH and DR19 with their own parallax columns (|b| not available
there, so parallax cut only).

## Not done
No other cuts; if the hypothesis fails, the flip stays unexplained (recorded as such).
