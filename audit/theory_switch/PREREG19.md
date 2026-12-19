# Pre-registration 19 (cycle 15): does the dust (and amplitude) trend survive with metallicities NOT on the APOGEE system?

Written 2026-12-19 ~05:13 UTC, after the globular-cluster thread reported (via the coordinator) that APOGEE-system
metallicities read LOWER for larger-amplitude stars (Magellanic Clouds, LMC 13.6σ at fixed brightness, colour and period),
and that the field "metal-poor = larger amplitude" trend is strong only on the APOGEE system and near zero with GALAH and
Gaia RVS. **Before any quantity below was computed and before the Gaia RVS metallicities are fetched.**
Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG19_FREEZE.txt`).

## Important point stated in advance
XP [M/H] (Andrae et al. 2023, xgboost) is trained on APOGEE labels, so it is ON the APOGEE system; so are APOGEE DR17 and
SDSS-V DR19. All "XP" results in cycles 1–14 are therefore exposed to the amplitude-dependent APOGEE bias. Only GALAH survey
[Fe/H] and Gaia RVS GSP-Spec [M/H] are independent of it. Dusty stars are also large-amplitude stars, so the dust trend could
be produced by that bias.

## Metallicities (fixed)
(a) Gaia DR4 RVS GSP-Spec calibrated [M/H] (gaiadr4.ap_rvs.mh_gspspec_calib) with the strict flag rule used elsewhere in the
project (first 13 characters of flags_gspspec all '0'), by DR4 source_id (GALAH source_id, DR19 sid, APOGEE source_id);
(b) GALAH DR4 survey [Fe/H] (GALAH sample only).

## Tests and rules
Samples, O-rich cut, K−W4, M_Ks bins, T_eff, extinction, OLS HC1 as in PREREG13/16; combination over the surveys with data.
**Multiple testing: cumulative 68 + 4 = 72 → |z| >= 3.40.** Discovery: also p < 0.05, same sign, in >= 2 surveys
(for U2, a single survey by construction: it can confirm or contradict, not establish).
- **U1 dust vs RVS [M/H]:** K−W4 (O-rich) on GSP-Spec [M/H]. "SURVIVES" if <= −3.40 sigma; "NOT SEEN" if |z| < 1 and the
  APOGEE-system slope on the same stars would have been >= 3 se(U1) in size (computed on the same stars with XP);
  else inconclusive.
- **U2 dust vs GALAH [Fe/H]:** same model, GALAH O-rich stars, GALAH survey [Fe/H]. Same rule (comparison: XP on the same stars).
- **U3 pulsation amplitude vs RVS [M/H]:** log10 A_puls (A_puls > 0). Same rule.
- **U4 LSP amplitude vs RVS [M/H]:** log10 A_LSP (has_LSP). Same rule.
Descriptive: for U1, U3, U4 the XP slope on the same stars and the ratio (RVS slope)/(XP slope); and the kinematic IV/O
recomputed with O on the RVS scale where the kinematic sample allows.

## Consequence stated in advance
If U1 and U2 are "NOT SEEN", the dust candidate is DOWNGRADED to "possibly an APOGEE-system amplitude bias" in REPORT_ja.md and
HANDOFF.md, whatever cycles 1–14 found.

## Not done
No other metallicity sources or flag rules; anything else exploratory.
