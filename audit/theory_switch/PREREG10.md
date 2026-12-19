# Pre-registration 10 (cycle 7): kinematic results with crowding controls, and metallicity versus age

Written 2026-12-19 ~04:45 UTC, after PREREG9 results were seen, **before any quantity below was computed** (only the count of
APOGEE stars with astroNN ages was checked: 9,163 of 9,240 table rows). Frozen by commit on `claude/lsp-theory-prereg`
(hash/time in `PREREG10_FREEZE.txt`).

## Part A — kinematic test with crowding and distance controlled (A1–A4 = outcomes G1–G4 of PREREG9)
Same data and models as `v9_test.py`, adding log10 d (DR3 parallax) and |sin b| as controls. Old, fast stars are more common
at high latitude, so position could still leak into V_pec; at fixed |sin b| and d it cannot.
Rule: **SURVIVES** if R (outcome on V_pec) has the sign of PREREG9's R_pred at >= bar; **FAILS** if |R| < 1 sigma;
else INCONCLUSIVE.

## Part B — metallicity versus age (APOGEE only; B1–B4 = log A_LSP, log(A_LSP/A_puls), log A_puls, K−W3)
APOGEE main sample with XP [M/H] and astroNN age (nn_age_lowess_correct > 0): Y ~ M_Ks bins + [M/H] + log10 age
(+ T_eff and AK_TARG for K−W3). Decision on the [M/H] coefficient: **METALLICITY ITSELF** if it keeps the sign of its
age-free value at >= bar; **AGE ABSORBS IT** if |z| < 1 and the age coefficient is significant at >= bar; else
INCONCLUSIVE. The age coefficient and the change of the [M/H] coefficient (with vs without age, same stars) are reported.
Caveats stated in advance: one survey only, so Part B cannot meet the two-survey discovery bar; astroNN ages are trained on
lower-luminosity giants and are less reliable for luminous LPVs; age and [M/H] are correlated.

**Multiple testing: cumulative 32 + 8 = 40 → |z| >= 3.23 for every test here.**
No other controls, age sources or outcomes; anything else exploratory.
