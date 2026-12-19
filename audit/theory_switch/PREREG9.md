# Pre-registration 9 (cycle 6): a kinematic population test that crowding cannot fake

Written 2026-12-19 ~05:00 UTC, after PREREG8 results were seen, **before any quantity below was computed and before the Gaia
DR3 kinematics are fetched**. Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG9_FREEZE.txt`).

## Why
|Z| at fixed distance is also a measure of sky crowding, and blending dilutes amplitudes. Space velocity relative to the local
Galactic rotation is a population (metallicity/age) proxy that does not depend on where on the sky a star is in the same way:
old, metal-poor stars move faster relative to the rotating disc. And the ratio A_LSP/A_puls is immune to dilution by
blended light (both amplitudes shrink by the same factor).

## Data and variables (fixed)
Same samples (GALAH, DR19 no flags minus 15 duplicates, APOGEE), XP [M/H]. From the Gaia DR3 archive (gaiadr3.gaia_source),
by DR3 source_id: pmra, pmdec, parallax, radial_velocity. Stars without a Gaia DR3 radial_velocity are dropped from this test.
Galactocentric velocities with astropy's default Galactocentric frame (v1.x defaults, R0 = 8.122 kpc, solar motion
(12.9, 245.6, 7.78) km/s); V_pec = sqrt(v_R^2 + (v_phi − 235 km/s)^2 + v_z^2), with v_phi signed so the disc rotates at
+235. Distances 1/parallax (DR3). Stars with V_pec > 500 km/s dropped.
Outcomes (M_Ks bins in every model): G1 = log10(A_LSP/A_puls) (stars with both components) — dilution-immune;
G2 = log10 A_LSP (has_LSP); G3 = log10 A_puls (A_puls > 0); G4 = K−W3 (+T_eff, + extinction column).
First stage F = slope of XP [M/H] on V_pec (per 100 km/s); reduced form R = slope of the outcome on V_pec (per 100 km/s);
O = slope of the outcome on [M/H]; R_pred = O × F.
**Multiple testing: cumulative 28 + 4 = 32 → |z| >= 3.17.** Discovery: also p < 0.05 and same sign in at least two surveys.

## Rules (per outcome)
First stage must be <= −3.17 sigma, else "test not possible".
- **REAL POPULATION EFFECT** if R has the sign of R_pred at >= 3.17 sigma.
- **NOT SEEN KINEMATICALLY** if |R| < 1 sigma while |R_pred| / se(R) >= 3.
- Otherwise **INCONCLUSIVE**.
IV = R / F reported descriptively.

## Not done
No other velocity definitions, cuts or outcomes; anything else exploratory.
