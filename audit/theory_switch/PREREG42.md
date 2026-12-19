# Pre-registration 42 (cycle 38): parallax errors and the LSP-amplitude–kinematics relation (cycle 34)

Written 2026-12-19 06:24 UTC. Cycle 35 (PREREG39) checked parallax errors only for dust (K−W4). Here the same check for the
quantity of cycle 34: log10 A_LSP on V_pec in the untouched Gaia-only stars. **Before the fit.** Frozen (`PREREG42_FREEZE.txt`).
## Model
Cycle 34 Q1 (n38_test.py: log10 A_LSP ~ M_Ks bins + V_pec + T_ANN + log d + |sin b|) on stars with parallax_over_error > 10,
plus log10(parallax_over_error) as a control.
- **X42:** V_pec coefficient. "NOT A PARALLAX-ERROR EFFECT" if >= +3.53σ; "PARALLAX-ERROR EFFECT" if |z| < 1; else "partly".
Cumulative 119 + 1 = 120 → |z| >= 3.53 (exact 3.529).
