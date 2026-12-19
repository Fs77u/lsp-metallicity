# Pre-registration 21 (cycle 17): a third metallicity system (GALAH) as instrument, and a direct test for an amplitude bias

Written 2026-12-19 ~05:17 UTC, after cycle 16, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG21_FREEZE.txt`).

## Why
Cycle 16 cancels any bias that is on the APOGEE system but not in Gaia RVS. If RVS shared the same amplitude bias, it would not
cancel. GALAH (optical HERMES, its own pipeline) is a third system; and the field data can test directly whether the APOGEE-
system metallicity reads larger-amplitude stars lower than RVS does (the globular-cluster thread's claim).

## Tests
Same samples, controls and code paths as PREREG19/20. **Multiple testing: cumulative 75 + 3 = 78 → |z| >= 3.42.**
- **W1 GALAH-instrumented dust slope (GALAH O-rich only):** 2SLS, XP instrumented by GALAH survey [Fe/H]; K−W4 ~ M_Ks bins +
  T_eff + extinction + XP_hat. Bootstrap errors (300, fixed seed). First-stage F > 10 required. "SURVIVES" if <= −3.42 sigma.
  (One survey: can confirm or contradict, cannot establish a discovery.)
- **W2 GALAH-instrumented LSP amplitude (GALAH has_LSP):** same with log10 A_LSP. Same rule.
- **W3 amplitude bias of XP relative to RVS (all three surveys):** (XP − RVS_all) ~ M_Ks bins + T_eff + RVS_all + log10 A_tot
  (RVS_all = calibrated GSP-Spec without flag cut; holding RVS fixed). "XP READS LARGE-AMPLITUDE STARS LOWER THAN RVS" if the
  log A_tot coefficient <= −3.42 sigma; "no relative amplitude bias" if |z| < 1; else inconclusive.

## Not done
No other instruments or covariates; anything else exploratory.
