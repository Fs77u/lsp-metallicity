# Pre-registration 44 (cycle 40): the metallicity-free LSP-amplitude–kinematics relation in all four samples, with the strict controls

Written 2026-12-19 06:25 UTC. Cycles 34, 37–39 tested log10 A_LSP on V_pec only in the untouched Gaia-only stars. Here the same
quantity in GALAH, DR19, APOGEE and Gaia-only together, with all controls at once. **Before the fit.** Frozen
(`PREREG44_FREEZE.txt`, sha256 included).
## Model
log10 A_LSP (stars with an LSP) ~ M_Ks bins + V_pec + temperature (survey T_eff for the three surveys as in z24_test.py, T_ANN
for Gaia-only) + log d + |sin b| + log10 P_LSP + log10(parallax_over_error), on stars with parallax_over_error > 10 and V_pec < 5.
Kinematics and parallax columns as in o39_test.py (all O-rich-filtered survey stars as in k35/o39; Gaia-only all).
- **Z44:** V_pec coefficient, inverse-variance combined over four samples. "METALLICITY-FREE LSP-AMPLITUDE RELATION IN ALL
  SAMPLES" if combined z >= +3.53 AND >= 3 samples positive with p < 0.05; "NOT SEEN" if |z| < 1; else "partly".
Cumulative 121 + 1 = 122 → |z| >= 3.53.
