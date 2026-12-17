# Pre-registration: a Gaia DR4 search for terrestrial giant-impact afterglows

Status: frozen at the commit that adds this file (2026-12-17), before any candidate
light curve has been downloaded or inspected. Thresholds that are left "to be set by
simulation" below are fixed in a second commit (`docs/thresholds.md`) that uses only
simulated light curves, and that commit also comes before any real candidate light curve
is downloaded. Anything not described here is exploratory and will be labelled so.

## 1. Question and prediction being tested

Tanna, Lock, Bonsor, Hodgkin & Clarke (2026, arXiv:2606.26026; "T26") model the
afterglow of collisions between rocky planets (0.2-4 Earth masses):

* initial luminosity 5e-5 to 1e-1 L_sun (mode about 5e-3 L_sun), emitting at about 2300-3000 K;
* luminosity halves in 1-2000 days (Table 2 of T26);
* light curve: unresolved rise (< 1 day), then a monotonic fade;
* detectable with Gaia mainly around M and late-K dwarfs (Teff < 3700 K);
* expected number visible in Gaia DR4 (5.5 yr): "0-13 (over 90 % chance of at least one)" in
  Sect. 3.2.1, "0-5" in Sect. 4. We test both numbers.

The physical prediction we add (from blackbody ratios, `scripts/bb_colors.py`): because the
remnant is cooler than the host, the excess is **redder when brighter**. For hosts of
3000-4200 K and a remnant of 2300-3000 K, the fractional excess in BP is 0.26-0.81 times the
G excess, in RP 1.04-1.26 times, and in WISE W1/W2 1.5-13 times. Starspots, flares and
accretion bursts on young M dwarfs give the opposite or no colour sign (bluer when brighter,
or redder when fainter).

## 2. Population (denominator)

Gaia DR4 `gaia_source` with
`phot_g_mean_mag < 19`, `bp_rp > 1.2`, `parallax_over_error > 5`, and
`M_G > 2.5 (BP-RP) + 1.5` (main-sequence side; removes giants). This is about 6e7 stars
(two 1/64 sky slices gave 5.7e5 and 1.65e6). Exact count is taken from the full query.

## 3. Pipeline (fixed order)

* **S1 (server side, `vari_summary`).** `num_selected_g_fov >= 20`, `abbe_mag_g_fov < A_cut`,
  `std_dev_over_rms_err_mag_g_fov > S_cut`, `mean_mag_bp - mean_mag_rp > 1.1`.
  A_cut and S_cut are set by simulation (Sect. 5) so that at least 80 % of injected detectable
  signals survive and the expected number of survivors is at most 5,000.
* **S2.** Join to the population of Sect. 2. Record RUWE, `ipd_frac_multi_peak`, neighbours.
* **S3.** Download G, BP, RP epoch photometry (DataLink) for every S2 survivor. Use only
  epochs without rejection flags.
* **S4 (template test).** Fit to G fluxes: M0 constant, M1 linear trend, M2 quadratic,
  M3 sinusoid (period 100-4000 d), M4 dip (inverted impact template), and
  **M5 impact**: `F = F0 [1 + A exp(-(t - t0)/tau)]` for t >= t0, `F = F0` before,
  t0 free (may lie before the first epoch, giving a pure fade), A > 0.
  A star passes S4 if `BIC(M5) < min BIC(M0..M4) - 10`,
  `tau ln2` in [15, 3000] d, and the fitted peak excess inside the data is at least
  3 times the median epoch error.
* **S5 (colour test).** Fit `F_BP = F0_BP [1 + a_BP x(t)]`, `F_RP = F0_RP [1 + a_RP x(t)]`
  with x(t) the fitted M5 shape. Pass if `a_BP/A < 1` and `a_RP/A > 1` together at 2 sigma
  (redder when brighter). Fail if `a_BP/A > 1` at 2 sigma (bluer when brighter).
  Otherwise "colour inconclusive".
* **S6 (vetoes).** Reject if any of: in `vari_microlensing`, or `vari_classifier_result` best class
  is CV, SN, AGN, BLAZAR, QSO, GALAXY with probability > 0.5; a brighter Gaia source within
  2 arcsec; `ipd_frac_multi_peak > 10`; the excess correlates with scan angle or with the
  local source density (checked by eye on the epoch table, documented per star).
  YSO-classified stars are **not** vetoed (impacts are expected in young stars); they must
  pass S5 like everyone else.
* **S7 (infrared, NEOWISE single exposures from IRSA).** Average per visit (about every 6 months,
  2014-2024). Pass if W1 or W2 shows an excess at the visits matching the Gaia excess,
  with sign = brighter and size >= the G excess, at 3 sigma combined. If NEOWISE has no
  usable data, "IR untested".
* **S8 (late time, ZTF via IRSA, 2018-).** Consistency check only: the fade must not reverse.

## 4. Outcome classes

* **Gold:** passes S4, S5 (redder when brighter), S6, S7.
* **Silver:** passes S4, S6, colour inconclusive or IR untested, never failing S5 or S7.
* Everything else is rejected; reasons are tabulated.

## 5. Efficiency (injection-recovery) and the rate test

* Simulated light curves use real DR4 epoch times (taken from DR4 epoch files of random
  population stars spread over the sky) and the measured DR4 error-versus-magnitude relation.
  Signals are drawn from T26 Table 2 (all 25 simulations x 3 orbital periods, L0 and
  t_half) and converted to G, BP, RP fractions with blackbody spectra (remnant 2650 K
  baseline; 2300 and 3000 K as variants) for each host's Teff and luminosity.
  Impact time uniform in [first epoch - 5 t_half, last epoch].
* Entry into `vari_summary` is emulated from a calibration set of random population stars
  with and without `phot_variable_flag` (or, if DataLink is unavailable, from the published
  DR4 variability-detection criteria, arXiv:2612.05842), and documented.
* Efficiency eps(star, impact) = probability to end as gold, and as gold+silver.
* **Expected number under T26 assumptions**, reproduced as in their Sect. 2.6: 1 % of stars
  younger than 100 Myr; planets per star triangular(0, 3, 8); impacts per planet
  Poisson(3) within 100 Myr, uniform in time; luminosity triangular in log between
  5e-5 and 1e-1 L_sun with mode 5e-3; t_half from the nearest Table-2 entry.
  N_exp = sum over the population of event rate x visibility window x eps.
* **Decision rule (primary):**
  * n_gold >= 1: report as candidate giant impact(s); no rate rejection.
  * n_gold = 0 and N_exp(gold) >= 3.0: the T26 baseline is rejected at p <= 0.05.
  * n_gold = 0 and N_exp(gold) < 3.0: T26 cannot be tested with this search; report only the
    90 % upper limit on the visible-event rate, `R90 = 2.3 / sum(eps x window)` per star per year,
    as a function of (L0, t_half), and the implied limit per young star under the 1 % assumption.
* Secondary: the same rule with gold+silver.

## 6. Exploratory (not part of the test)

* Gaia science alerts (`science_alerts`) on population stars: look for impact-like alerts.
* Stars passing the inverted template M4 (long, deep dimming): listed as a catalogue of
  dust-occultation candidates.
* Restriction to stars in young open clusters (UCC, age < 100 Myr).

## 7. Known weaknesses stated in advance

* T26's luminosity and cooling times are uncertain by an order of magnitude; results are
  given on a grid, not only for the baseline.
* The emulation of DR4 variability detection is approximate; its effect on eps is reported.
* Gaia's anonymous archive limits queries to about 60 s; slices are used. If DataLink stays
  unavailable, S3 is delayed, not changed.
