# Pre-registration 46 (cycle 42): the paper's main QUANTITY (LSP-dominant fraction) against kinematics, all four samples

Written 2026-12-19 06:33 UTC. Cycle 36 (PREREG40) found no change of the LSP fraction with V_pec in the Gaia-only stars only.
The paper's main quantity is the LSP-dominant fraction. **Before any fraction-vs-kinematics fit in the survey samples.**
Frozen (`PREREG46_FREEZE.txt`, sha256 included).
## Model (OLS linear probability, HC1; samples, kinematics, ϖ/σ > 10 and controls as cycle 40 / t44_test.py but WITHOUT the
LSP-period term, because the outcome includes stars without an LSP)
- **D46a dominance:** y = 1 if A_LSP > A_puls (no LSP counts as 0) ~ M_Ks bins + V_pec + temperature + log d + |sin b| +
  log10(ϖ/σ). V_pec coefficient combined over four samples.
- **D46b presence:** y = 1 if an LSP component exists. Same model.
Verdict for each: "FRACTION RISES IN KINEMATICALLY HOT STARS" if combined z >= +3.54 AND >= 2 samples positive at p < 0.05;
"FRACTION FALLS" if <= −3.54 with >= 2 samples negative; "NO CHANGE" if |z| < 1; else "inconclusive".
Cumulative 124 + 2 = 126 → |z| >= 3.54. Reading stated in advance: a positive result would be a metallicity-readout-free
population effect on the paper's quantity, still subject to catalogue-entry selection.
