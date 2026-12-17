# Thresholds fixed by simulation (second pre-registration commit)

Written 2026-12-17 before any candidate light curve was downloaded (DataLink was returning
HTTP 500 all day, so no light curve could have been looked at). Only simulated light curves
and server-side summary statistics of the real population (no light curves) were used.

## Simulation (`scripts/sim.py`)

* 20,000 injections per run; real DR4 epoch times from 79 sky positions; per-transit G noise
  = (25th percentile of the per-CCD scatter of population stars at that magnitude) / 3;
  BP/RP noise from `phot_bp/rp_mean_flux_over_error` and `n_obs`.
* Impacts drawn uniformly from the 75 (L0, t_half) entries of T26 Table 2, capped at 0.1 L_sun;
  remnant 2650 K blackbody; host Teff from BP-RP (dwarf sequence); host G luminosity from M_G.
* About 16-17 % of injections pass the S4 template test (`s4`); about 25 % have a true peak
  excess >= 3 sigma (the T26 detectability definition).

## Deviation from the pre-registration, stated before seeing candidates

The pre-registration asked for S1 cuts that keep >= 80 % of S4-detectable injections **and**
leave <= 5,000 stars. With `abbe` and `std_dev_over_rms_err` alone this is impossible: the
background is about 1.8 million K/M dwarfs (mostly flaring and spotted M dwarfs). We therefore:

1. **Base cut (server side):** `abbe_mag_g_fov < 1.0`, `std_dev_over_rms_err_mag_g_fov > 1.1`,
   `skewness_mag_g_fov < -0.2`, `num_selected_g_fov >= 20`, joined to the population.
   Keeps 92 % of S4-detectable injections.
2. **Impact-likeness score:** a gradient-boosting classifier (`scripts/score_model2.py`,
   saved model `score_model2.joblib`) trained on S4-passing injections (positives) against
   real base-cut stars from two sky slices (background). Features: log Abbe (G, BP, RP),
   skewness, log(kurtosis + 3.5), trimmed-range / range, log std/err, log range,
   Pearson(G, RP), Spearman(G, BP).
3. **Final S1/S2 list = the 5,000 highest scores over the whole sky.** On the background slice
   this corresponds to score > ~0.95 and keeps ~59 % of S4-detectable injections
   (cross-validated). The exact efficiency is recomputed with the threshold actually reached.

## Consequence for the rate test (computed in advance)

With the T26 assumptions (1 % of stars younger than 100 Myr, 11 impacts per young star in
100 Myr), the population of ~6e7 K/M dwarfs and our efficiencies (`scripts/nexp.py`):

| stage | efficiency (all injections) | expected number |
|---|---|---|
| T26 detectability (peak >= 3 sigma) | 0.25 | 0.11 |
| S4 template | 0.16 | 0.07 |
| final list + S4 | 0.10 | 0.05 |
| gold (adds redder-when-brighter and NEOWISE >= 3 sigma) | 0.015 | 0.01 |

So N_exp(gold) << 3: by the pre-registered rule, **T26 cannot be tested by this search**;
the outcome will be a candidate list and an upper limit on the visible-event rate. For
comparison, the same T26 assumptions give about 11 impacts inside the DR4 window over all
1.8e9 Gaia stars, before any detectability cut.
