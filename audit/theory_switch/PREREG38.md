# Pre-registration 38 (cycle 34): a metallicity-free check of the paper's main result in the untouched Gaia-only stars

Written 2026-12-19 06:17 UTC after the correction that Gaia RVS (both pipelines) reads LSP stars low, so no RVS metallicity
can settle the readout question. Cycles 6–7 found, without any metallicity, that kinematically hotter giants have larger LSP
amplitudes in the three survey samples (+7.8σ with distance and latitude controlled). **Before any kinematic fit of
amplitudes in the Gaia-only sample.** Frozen (`PREREG38_FREEZE.txt`).
## Model (j34_test.py sample and V_pec; M_Ks bins; T_ANN/1000, log d, |sin b|; OLS HC1)
- **Q1:** log10 A_LSP (stars with an LSP) on V_pec. "REPLICATED (METALLICITY-FREE)" if >= +3.52σ; "NOT REPLICATED" if |z| < 1;
  else inconclusive.
- **Q2:** log10 (A_LSP / A_puls) (both > 0) on V_pec — immune to light dilution by blending. Same rule.
Cumulative 113 + 2 = 115 → |z| >= 3.52. Reading stated in advance: kinematics cannot separate metallicity from age/mass, so
a replication shows a real population effect on LSP amplitude, not specifically a metallicity effect.
