# PREREG1 — catalogue-entry model with catalogue-independent Gaia summaries (GALAH universe)

Written 2026-12-19 ~04:35 UTC, before any of the quantities below were computed. Frozen by the sha256 + time in PREREG_FREEZE.txt.
Data already downloaded but not analysed: GALAH DR4 giants (datacentral TAP), DR4 LPV rows for them, DR4 gaia_source photometric summaries.

## Universe and labels
- Universe U: GALAH DR4 bright cool giants with exactly the cuts of `audit/referee5/x_galah_entry.py` (flag_sp=0, flag_fe_h=0,
  snr_px_ccd3>=30, logg<2, 3200<=Teff<=4500, not C-rich, plx/err>5, M_Ks<-4.5): N = 10,487 (count checked, no outcome looked at).
- Entry E = 1 if the star is in gaiadr4.vari_long_period_variable with score_lpv >= 3 (variant: any score).
- y (LSP-dominant) for entrants: the paper's classification (auditlib.lspclass.split_fourier on the DR4 Fourier model, Eq. 10 with f=1).
- Catalogue-independent variability: sigma_G = 1.0857 * sqrt(phot_g_n_obs) / phot_g_mean_flux_over_error (mag), from gaia_source,
  available for (almost) every star whether catalogued or not. Also G = phot_g_mean_mag, n = phot_g_n_obs.
- Every fit uses M_Ks bins of 0.25 mag (as in the paper) and [Fe/H] = GALAH fe_h. Errors: 300 bootstrap resamples of U
  (entry model refitted in every resample) unless stated.

## Baseline (descriptive, reproduces existing numbers)
B0a: logit P(E | U) on [Fe/H] (expected ≈ −0.69, the v4 GALAH entry slope). B0b: logit P(y | E) on [Fe/H] (paper estimand in this universe).

## E1 (descriptive): does entry depend on [Fe/H] beyond variability?
logit P(E) = M_Ks bins + cubic polynomial in log10 sigma_G + quadratic in G + log10 n + beta_cond [Fe/H].
Report beta_cond. Expectation if entry is a pure amplitude threshold: |beta_cond| much smaller than |B0a|.

## E2 (MAIN): inverse-probability-weighted (IPW) paper estimand
Weights w = 1/p_hat for entrants, p_hat from the E1 model (including [Fe/H]). Stars with p_hat < 0.05 are outside common support:
the estimand is restricted to giants with p_hat >= 0.05 (entrants and non-entrants alike; the count is reported).
Weighted logit of y on [Fe/H] (+ M_Ks bins) over entrants with p_hat >= 0.05 → beta_IPW (bootstrap SE, entry model refitted).
Assumption stated in advance: given sigma_G, G, n, M_Ks and [Fe/H], the LSP status of a giant does not depend on whether it entered
the catalogue (missing at random). This is not testable here; PREREG2 tests it with light curves.
Rule: beta_IPW < 0 at >= 2 sigma → "survives the entry correction"; |beta_IPW| < 1 sigma → "explained by catalogue entry"; else "gray".
Variant (reported, does not change the verdict): any-score entry; p_hat floor 0.02 and 0.10.

## Not done / limits stated in advance
- sigma_G mixes LSP and pulsation variability, so the weights cannot separate "more LSPs" from "larger LSPs".
- No new conditions will be tried to find significance. Anything added after seeing results is labelled exploratory.
