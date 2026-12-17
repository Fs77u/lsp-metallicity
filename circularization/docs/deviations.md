# Deviations from the pre-registration

Recorded before gamma was computed.

## 1. GSP-Spec quality flags (2026-12-17, after download, before any fit)

The pre-registration used the DR3 recipe "first 13 characters of flags_gspspec are 0".
In DR4 the flag string has a different layout (Palicio+2026, arXiv:2612.03724,
Table F.4): positions 0-2 are vbroad-induced biases, 3-5 RV-error biases, 6 flux
noise, 7 extrapolation, 8-11 negative/NaN flux, emission, null errors.  Of 60,185
binaries in the Teff/logg window **none** has positions 0-2 equal to 0: the combined
RVS spectrum of a short-period SB1 is smeared by the orbital motion, which GSP-Spec
reads as line broadening.  So the DR3 recipe (and its 7-character fallback) selects
zero stars, and the DR4 paper's own recommendation (positions 0-11 all 0) also does.

New definition (frozen in `circ.dr4_gspspec_ok`):
* strict: positions 3-11 all 0 (the DR4 recommendation without the vbroad flags):
  2,573 stars -> below the pre-registered 3,000 threshold, so
* relaxed (used, as the pre-registration's fallback rule says): positions 3-7 <= 1 and
  8-11 = 0: 10,179 stars before the [M/H] range cut.

Consequence: system A metallicities come from orbit-smeared spectra.  The vbroad-[M/H]
flag (position 2) is added as an extra robustness split (flag 0/1 vs 2/9).  System B
(XGBoost, from low-resolution XP spectra, insensitive to Doppler smearing) is the
cleaner metallicity for binaries.
