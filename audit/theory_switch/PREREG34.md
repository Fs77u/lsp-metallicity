# Pre-registration 34 (cycle 30): the kinematic dust gradient in the untouched Gaia-only sample

Written 2026-12-19 after cycle 29 (APOGEE: V_pec gradient +5.0σ, not explained by astroNN age; high-S/N ANN [M/H] shows no
dust trend). **Before kinematics for the Gaia-only stars are fetched.** Frozen by commit (`PREREG34_FREEZE.txt`).
## Data and model
Cycle-21 Gaia-only sample (a25_test.py, O-rich by Gaia, |b| > 5°, ϖ/σ > 5, untouched). Kinematics from gaiadr3.gaia_source
(ra, dec, pmra, pmdec, parallax, radial_velocity) by source_id (DR4 id used as DR3 id, as in PREREG22); V_pec computed exactly
as v9_test.py (astropy Galactocentric defaults, |v − (0, 235, 0)| per 100 km/s), V_pec < 5 kept.
- **K1:** K−W4 ~ M_Ks bins + V_pec + T_ANN/1000 + log10 d + |sin b|. "REPLICATED IN UNTOUCHED STARS" if V_pec coefficient
  >= +3.50σ; "NOT REPLICATED" if |z| < 1; else inconclusive.
- **K2:** same plus ANN [M/H], on stars with RVS S/N above the sample median: V_pec coefficient. "NOT METALLICITY" if it stays
  >= +3.0σ when K1 replicates; "METALLICITY COULD EXPLAIN" if |z| < 1; else "partly".
Cumulative 106 + 2 = 108 → |z| >= 3.50. Single sample: replication only.
