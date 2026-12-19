# Pre-registration 43 (cycle 39): log10 A_LSP vs V_pec at fixed LSP period (untouched Gaia-only stars)

Written 2026-12-19 06:25 UTC. LSP amplitude grows with LSP period; if kinematically hot stars simply have longer LSPs, holding
the LSP period fixed would remove the cycle-34 relation (log10 A_LSP on V_pec, +10.2σ). **Before the fit.** Frozen
(`PREREG43_FREEZE.txt`, sha256 included).
## Model
Cycle 34 Q1 (n38_test.py) plus log10 P_LSP (the LSP period from the same DR4 Fourier model; stars with finite P_LSP).
- **Y43:** V_pec coefficient. "SURVIVES AT FIXED LSP PERIOD" if >= +3.53σ; "REMOVED BY LSP PERIOD" if |z| < 1; else "partly".
Descriptive: the log10 P_LSP coefficient; the same fit with log10 P_puls instead.
Cumulative 120 + 1 = 121 → |z| >= 3.53.
