# Pre-registration 33 (cycle 29): is the kinematic dust gradient an age effect? (APOGEE astroNN ages)

Written 2026-12-19 after cycle 28. Remaining readout-free fact: dusty O-rich LPVs are kinematically hotter at fixed M_Ks,
T_eff, extinction, distance and latitude (cycle 20: +0.038 ± 0.008 per 100 km/s; APOGEE +5.2σ). Older populations are
kinematically hotter; older (lower-mass) AGB stars could be dustier for reasons other than metallicity. APOGEE DR17 provides
astroNN ages (nn_age_lowess_correct, stage4_apogee_stars.parquet, matched by source_id). **Before any fit with age.**
Frozen by commit (`PREREG33_FREEZE.txt`).
## Model (APOGEE O-rich sample with K−W4 and kinematics, as z24_test.py; age in Gyr; finite ages only; OLS HC1, M_Ks bins)
- **J1:** K−W4 ~ bins + age + T_eff + extinction + log d + |sin b|. "OLDER STARS DUSTIER" if age coefficient >= +3.50σ;
  "YOUNGER STARS DUSTIER" if <= −3.50σ; else "not shown".
- **J2:** the V_pec coefficient in K−W4 ~ bins + V_pec + age + controls, compared with the same stars without age.
  "AGE EXPLAINS IT" if the V_pec coefficient with age has |z| < 1 AND is less than half the coefficient without age;
  "NOT EXPLAINED BY AGE" if it stays >= +3.0σ; else "partly".
Cumulative 104 + 2 = 106 → |z| >= 3.50. APOGEE only (single survey): explanatory.
Caveat stated in advance: astroNN ages are derived from APOGEE spectra (via [C/N] etc.) and may share APOGEE's amplitude
readout problems; for luminous LPV giants (log g < 1) they are extrapolations.
