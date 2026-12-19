# Pre-registration 14 (cycle 10): could dust be lowering the measured metallicity?

Written 2026-12-19 ~04:55 UTC, after cycle 9, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG14_FREEZE.txt`).

## Why
If circumstellar dust (reddening, veiling, extended atmospheres) makes a star's spectrum look metal-poor, "dusty = metal-poor"
appears without any real link. Three checks with different exposure to that bias:
(1) a spectrum-free population proxy (kinematics) must reproduce the dust gradient with the size the [M/H] slope predicts;
(2) if the optical XP readout is biased by dust, XP − survey [Fe/H] (optical vs mostly near-IR/optical spectroscopy) should
fall with dust; (3) the survey spectroscopic [Fe/H] should show the dust trend too.

## Set-up
O-rich samples and K−W4 as in PREREG13 (`c13_test.py`); M_Ks bins, T_eff, extinction; OLS HC1; combination over GALAH, DR19,
APOGEE. **Multiple testing: cumulative 55 + 3 = 58 → |z| >= 3.34.** Discovery: also p < 0.05, same sign, in >= 2 surveys.

## Tests and rules
- **R1 Kinematic reduced form:** K−W4 on V_pec with log10 d and |sin b| controlled (Gaia DR3 kinematics as PREREG9/10).
  "REAL POPULATION GRADIENT" if R >= +3.34 sigma. Descriptive: IV = R / F (F = XP [M/H] on V_pec with the same controls)
  compared with the [M/H] slope O on the same stars; IV/O near 1 means the readout bias is small.
- **R2 Readout check:** (XP − survey [Fe/H]) on K−W4 (+bins, T_eff, extinction). "XP READOUT BIASED BY DUST" if the slope
  <= −3.34 sigma (more dust → XP reads lower than the survey); "no readout bias detected" otherwise.
- **R3 Survey metallicity:** K−W4 on survey [Fe/H] (instead of XP). "SEEN WITH SPECTROSCOPIC [Fe/H]" if <= −3.34 sigma.

## Not done
No other proxies, bands or metallicity scales; anything else exploratory.
