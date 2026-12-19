# Referee 2, item 7: "use DR4 epoch GSP-Spec to measure [M/H] and Teff vs LSP phase"

**Verdict: the product exists, but not for LSP stars. The requested test is
infeasible (pre-registered gate failed: 0 of the required 30 LSP stars).**
Pre-registration: `PREREGISTRATION.md` (committed before any LPV epoch value was read).
Reproduce: `python audit/epoch_gspspec/run.py` (Gaia TAP, ~1 min).

## What the referee claimed
"Gaia DR4 includes an epoch-based GSP-Spec analysis for variable stars" (citing
Gaia Collaboration 2026, arXiv:2612.04247), implying it can be applied to LSP stars.

## What DR4 actually provides
- Table `gaiadr4.ap_rvs_epoch`: 363,457 transits of 9,776 sources.
- Table description and DR4 online documentation Sect. 16.4.8: results
  "uniquely from GSP-Spec for **Cepheids and RR Lyrae stars**".
  arXiv:2612.04247 (Sect. 1/2) says the same: epoch GSP-Spec only "for selected
  sets of objects ... variable stars", pointing to Sect. 16.4.8.2. It never
  mentions long-period variables or Miras.
- Server-side joins: 6,403 sources in `vari_rrlyrae`, 3,140 in `vari_cepheid`
  (29 in both), 262 others. Of those, 15 are in `vari_long_period_variable`
  (a negligible fraction of the DR4 LPV catalogue).
- The referee's other DR4 product, TGE, is real (`total_galactic_extinction_map`),
  but it is a **2-D** map of the total extinction along each line of sight
  (foreground to extragalactic objects), not a 3-D map; it cannot replace a
  distance-resolved extinction for stars within a few kpc.

## The 15 LPVs that happen to have epoch GSP-Spec (`lpv15_summary.csv`)
- `lsp_dom` (paper's definition): **0**. `lsp_any`: 2.
- Epochs passing the strict 13-character flag rule used in the paper: **0 of 409**.
- Epoch [M/H] medians -3.5 to +0.2 with robust scatter typically ~1 dex
  *within a single star*; Teff scatter typically 300-1500 K. The GSP-Spec grid
  was run on RR Lyr/Cepheid-like spectra; for cool LPVs single-transit values
  are noise-dominated (`fig_lsp_phase.png`, all points flagged).

## Consequence for the response letter
The request cannot be met with DR4: there is no epoch GSP-Spec for LPVs, and the
few incidental LPV entries carry no usable metallicity. The phase-resolved test
we *can* do is the APOGEE visit-level one already in the paper (Sect. 4.7); the
referee's concerns about that test (S/N weighting, phase coverage) are handled
separately.
