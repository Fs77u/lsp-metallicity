# Pre-registration EP: LSP classification from Gaia DR4 epoch photometry for all GALAH giants (catalogue members or not)

Written 2026-12-19 ~07:50 UTC, before any epoch light curve of the sample was downloaded or analysed
(one APOGEE star and three others were fetched only to test the datalink service; they are not used for any decision here).

## Question
The paper's slope is conditional on entry into the DR4 LPV catalogue, which itself depends on metallicity and on variability
(collider). The ASAS-SN direct count of the parallel analysis lacked power (labels keep ~9% of a true slope). Here the same
Gaia DR4 G-band epoch photometry that the catalogue was built from is classified with one fixed algorithm for *every* giant,
inside or outside the catalogue, so that P(LSP-dominated | giant) can be measured without conditioning on entry.
(The parallel analysis also pre-registered a Gaia epoch-photometry test, but its files are not available here; this is an independent version.)

## Sample (fixed, from the GALAH table only)
GALAH DR4 cool giants with the cuts of audit/followup3 (flag_sp=0, flag_fe_h=0, S/N ccd3 ≥ 30, logg < 2, 3200 ≤ Teff ≤ 4500 K,
carbon cut [C/Fe]−[O/Fe] ≤ 0.2, best spectrum per star), parallax/error > 5, M_Ks < −4.5 (A_Ks from GALAH), Magellanic Clouds removed:
10,135 stars. All are requested; stars returned with fewer than 20 usable G epochs are dropped and counted.

## Light-curve processing (identical for every star)
- G-band epochs (`g_obs_time`, `g_flux`, `g_flux_error`) from datalink EPOCH_PHOTOMETRY; keep finite flux > 0; reject epochs
  more than 5 robust sigma (MAD) from the median magnitude after the first fit (one iteration). Magnitudes m = −2.5 log10 flux.
- Iterative pre-whitening with a floating-mean generalized Lomb–Scargle on the DR4 frequency range 0.00034–0.03 d⁻¹
  (33–2,941 d), grid step 1.7e-5 d⁻¹ (Mowlavi et al. 2026). Up to three frequencies; frequency k is accepted if its
  false-alarm probability (Baluev) < 0.001 on the current residuals; after each acceptance all accepted sinusoids are refitted jointly.
- Amplitude of each component: semi-amplitude in mag of the joint fit, multiplied by a scale factor s that maps it to the
  catalogue's `model_g_amplitude` convention. s is the median ratio catalogue/own for catalogue members (score_lpv ≥ 3) whose own
  and catalogue dominant periods agree within 10%; it is computed from periods and amplitudes only, before any metallicity is joined.
- Dominant period = accepted component with the largest amplitude. Star is "LSP-dominated" (y=1) if a dominant component exists and
  satisfies Eq. 10 of the paper (A < 0.35 mag and A < 1e-7 P^2.5); stars with no accepted component, or whose dominant component
  fails Eq. 10, have y=0. "Any LSP" (y_any): any accepted component satisfies Eq. 10.
- No ellipsoidal removal (it needs the RV amplitude, unavailable for non-members); members are treated the same way.

## Tests (logit with 0.25-mag M_Ks bins as in the paper, plus G and log number of epochs; [Fe/H] from GALAH)
- **E0 (calibration, reported first):** agreement of own labels with catalogue labels for members (score_lpv ≥ 3, catalogue
  classification as in audit/followup3): sensitivity and false-positive rate; dilution factor of a slope estimated as in v4.14
  by simulation (true slope −0.4 applied to catalogue labels, misclassification with the measured rates by [Fe/H] tercile).
- **E1 (main):** β of P(y=1 | giant) over all giants.
- **E2:** β among giants that are not catalogue members (any score) and among members (score ≥ 3), with own labels.
- **E3:** β of P(y_any | giant) over all giants.
- **E4 (consistency):** β of P(catalogue member with catalogue LSP-dominated | giant) on the same stars, for comparison with E1.

## Decision rules for E1 (fixed now)
- E0 must give sensitivity ≥ 0.7 and false-positive rate ≤ 0.15; otherwise E1 is reported as "under-powered classification"
  together with its dilution-corrected value and no verdict is drawn.
- If E0 passes: β_E1 < 0 with z ≤ −2 → "the association survives without conditioning on catalogue entry";
  the 95% interval of β_E1 lies entirely above −0.30 → "catalogue entry produces the association";
  otherwise "grey".

## Deviations
Any change to the above after data are seen will be listed as a deviation in REPORT.md and labelled exploratory.
