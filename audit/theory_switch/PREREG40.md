# Pre-registration 40 (cycle 36): does the LSP SHARE change with kinematics in the untouched Gaia-only stars?

Written 2026-12-19 06:20 UTC. Cycle 34 (PREREG38) tested the LSP AMPLITUDE (log10 A_LSP, +10.2σ) and the ratio
log10(A_LSP/A_puls) (+1.6σ) against V_pec; the share of stars that show an LSP was not tested. **Before any fit of LSP share
on kinematics in this sample.** Frozen (`PREREG40_FREEZE.txt`; hash listed in FREEZE_MANIFEST.md afterwards).
## Model (the cycle-34 sample: j34_test.py Gaia-only stars with V_pec < 5, T_ANN, log d, |sin b|; M_Ks bins; OLS HC1 linear
probability model)
- **S1 LSP presence:** y = 1 if the DR4 Fourier model has an LSP component (finite A_LSP), else 0; on V_pec.
- **S2 LSP dominance:** y = 1 if A_LSP > A_puls (both from the same model; stars with no LSP count as 0); on V_pec.
Verdicts: "MORE LSP IN KINEMATICALLY HOT STARS" if coefficient >= +3.52σ; "FEWER" if <= −3.52σ; "NO CHANGE" if |z| < 1; else
"inconclusive". Cumulative 116 + 2 = 118 → |z| >= 3.52.
Caveat stated in advance: presence depends on Gaia's detection of a second period, which depends on brightness and sampling;
log d and |sin b| are controlled but not magnitude or number of epochs.
