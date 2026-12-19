# Pre-registration 11 (cycle 7, supplement): metallicity at fixed kinematics, kinematics at fixed metallicity

Written 2026-12-19 ~04:46 UTC, after PREREG10 was frozen and **before any PREREG10 or PREREG11 quantity was computed**.
Added at the coordinator's request (the kinematic proxy mixes metallicity with age/mass). Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG11_FREEZE.txt`).

## Test
All three surveys (GALAH, DR19 no flags minus duplicates, APOGEE), stars with XP [M/H] and Gaia DR3 kinematics, as in
`v9_test.py`. For each outcome G1 log(A_LSP/A_puls), G2 log A_LSP, G3 log A_puls, G4 K−W3 (+T_eff, extinction):
Y ~ M_Ks bins + [M/H] + V_pec (+ controls). Two coefficients per outcome, both decided:
- b_M ("metallicity at fixed kinematics"): **METALLICITY EFFECT** if b_M has the sign of the [M/H]-only slope O at >= bar.
- b_V ("kinematic age/mass at fixed metallicity"): **AGE/MASS EFFECT** if b_V > 0 (same sign as PREREG9's R) at >= bar.
Both, one or neither can hold. Discovery additionally needs p < 0.05, same sign, in at least two surveys.
**Multiple testing: cumulative 40 (to PREREG10) + 8 = 48 → |z| >= 3.28.**

## Method-choice record (also in RESULTS.md)
The kinematic proxy of cycle 6 was chosen after cycles 4–5 (height |Z|) raised the crowding caveat. That is a re-choice of
method after seeing results; every test of cycles 4, 5, 6 and 7 is counted in the cumulative number above, so the threshold
already pays for the switch.
