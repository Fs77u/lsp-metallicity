# Pre-registration 22 (cycle 18): replication in an untouched Gaia-only sample with Gaia RVS metallicities (no correction)

Written 2026-12-19 ~05:20 UTC, after cycle 17 and the coordinator's request for a replication on an independent metallicity
and an untouched star sample WITHOUT the cycle-16 correction. **Before any data below are fetched or computed.**
Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG22_FREEZE.txt`).

## Sample (fixed)
Gaia DR4 long-period variables with score_lpv >= 3 and chemical_type = 'O' (Gaia's own O/C classification), with a Gaia DR4
RVS GSP-Spec calibrated [M/H] passing the strict flag rule (flags_gspspec starting with 13 zeros), parallax_over_error > 5,
|b| > 5 deg (to keep extinction small, since no extinction is applied), EXCLUDING every star in the GALAH, DR19 and APOGEE samples
used so far (by source_id). 2MASS K_s via gaiadr3.tmass_psc_xsc_best_neighbour → gaiadr1.tmass_original_valid; AllWISE W4 via
gaiadr3.allwise_best_neighbour → gaiadr1.allwise_original_valid (W4 ph_qual A/B and cc_flags '0'); DR4 source_id used as the DR3
id for both joins. M_Ks = K_s + 5 log10(parallax/100), no extinction; M_Ks < −4.5. T_eff = teff_gspspec_calib.
Amplitudes A_LSP, A_puls, A_tot from the DR4 Fourier model exactly as in `h4_test.py`.
Metallicity = RVS strict [M/H] only (not XP, not instrumented).

## Tests and rules (OLS HC1, M_Ks bins on the fixed grid)
**Multiple testing: cumulative 78 + 3 = 81 → |z| >= 3.43.** This is one survey (Gaia), so it can replicate, not by itself meet
the two-survey discovery bar; as an internal check it is also split into two halves by Galactic longitude (0–180, 180–360 deg),
reported descriptively.
- **X1 dust:** K−W4 ~ bins + [M/H]_RVS + T_eff. "REPLICATED IN AN UNTOUCHED SAMPLE" if <= −3.43 sigma; "NOT REPLICATED" if
  |z| < 1; else inconclusive.
- **X2 LSP amplitude:** log10 A_LSP ~ bins + [M/H]_RVS (has_LSP). Same rule.
- **X3 pulsation amplitude:** log10 A_puls ~ bins + [M/H]_RVS (A_puls > 0). Same rule.

## Not done
No other cuts, metallicities or corrections; anything else exploratory.
