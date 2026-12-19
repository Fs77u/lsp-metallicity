# Pre-registration: LSP-phase dependence of DR4 epoch GSP-Spec (referee 2, item 7)

Written 2026-12-19 ~02:55 UTC, BEFORE any epoch [M/H] / Teff value of an LPV was looked at.

## What was already known when this was written (product census only)
- `gaiadr4.ap_rvs_epoch` exists: 363,457 transit rows, 9,776 sources.
- Official DR4 documentation (Sect. 16.4.8) and the table description: results
  "uniquely from GSP-Spec for Cepheids and RR Lyrae stars".
- Server-side joins: 6,403 sources are in `vari_rrlyrae`, 3,140 in `vari_cepheid`
  (29 in both); of the remaining 262, 15 are in `vari_long_period_variable`.
- Only the source IDs, LPV-table periods and amplitudes of those 15 were inspected.

## Question
Do epoch GSP-Spec [M/H] and Teff vary with LSP phase in LSP stars, and is the
phase-averaged [M/H] offset large enough (|offset| >= 0.04 dex, the size that
would manufacture the paper's pillar) to matter?

## Feasibility gate (decides whether a test is run at all)
A test is run only if >= 30 LSP stars (paper definition, `lsp_flags` on the
dominant G period) each have >= 10 epochs with GSP-Spec flags passing the
strict 13-character rule (first 13 flag characters '0'). Otherwise the result is
declared INFEASIBLE and only a descriptive per-star table is reported, with no
claim either way.

## Test (only if the gate passes)
Per star: fit mh_epoch = m0 + a cos(2 pi phi) + b sin(2 pi phi), phi = LSP phase
from the DR4 LPV model (frequency, model_g_phase, model_reference_time);
same for Teff. Population: inverse-variance mean of the semi-amplitude and of the
[M/H] value at G-maximum vs G-minimum; pass/fail threshold as above.

## Descriptive branch (if the gate fails)
For every one of the 15 LPV-table sources: score_lpv, lsp_dom, number of epochs,
number passing strict flags, median and robust scatter of epoch [M/H] and Teff,
and (for lsp_dom stars with >= 5 good epochs) a phase plot. No significance is
quoted.
