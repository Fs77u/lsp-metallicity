# Briefing for referee review: the central claim of our planned paper (2026-12-15)

## The claim ("the pillar")
Among luminous red giants (upper RGB / early AGB, oxygen-rich, Milky Way), at fixed luminosity
(and, as far as we can test, fixed mass), metal-poor stars show Long Secondary Periods (LSPs,
"sequence D", P_LSP ~ 200-1500 d, ~9x the pulsation period) MORE often than metal-rich stars.

## Data and definitions
- Gaia DR4 LPV catalogue (Mowlavi+2026). LSP = the dominant (largest-amplitude) catalogue period
  satisfies the FPR Eq.10 LSP criterion (long period, well above the pulsation sequences).
  Main sample: score_lpv>=3, within 3 kpc, -5 < M_RP < -1, ellipsoidal variables removed, 14,107 stars.
- Metallicity: XGBoost [M/H] from Gaia XP spectra trained on APOGEE (Andrae+2023 style). Strictly
  flagged Gaia GSP-Spec [M/H] as a second yardstick. Gaia GSP-Phot is NOT used (broken for LPVs, r=0.10).
- Statistic: logistic regression of LSP yes/no on [M/H] with luminosity-bin intercepts; beta = slope per dex.

## Evidence already in hand
E1. Main result: beta = -0.57 /dex (7.5 sigma); main band -3.8 < M_RP < -2: beta = -0.88 +/- 0.09.
    Strongest near the RGB tip (M_Ks ~ -6..-7, beta ~ -0.8); faint RGB ~0; bright AGB -0.1..-0.3
    (88,000 AGB stars with extinction-corrected 2MASS Ks; an earlier positive AGB slope was a Mira artefact).
E2. Controls that do not remove it: FLAME mass and age, tangential velocity, thin disc only (-0.78),
    kinematic-age quartiles (each -0.7..-1.5), high latitude |b|>30 (-1.47 +/- 0.41), conditioning on
    pulsation amplitude, period and colour, dust-free stars only (E(Ks-W3)<0.1: -0.85, 6.9 sigma).
E3. Yardstick checks: APOGEE DR17 [Fe/H] directly (2,723 LPVs): beta = -0.36 +/- 0.12 (3.1 sigma); same stars
    APOGEE -0.47 vs XGBoost -0.64. XGBoost vs APOGEE for LPVs: r = 0.92, offset +0.03, scatter 0.11 dex,
    no trend with J-Ks. Adding Teff as covariate weakens it to -0.22 +/- 0.16 (low-Z stars are hotter at fixed L).
E4. Selection bias (injection-recovery with an emulator of the Gaia DR4 period pipeline, 26,000 injections):
    at the same LSP amplitude, metal-poor stars are LESS likely to be flagged (larger pulsation amplitude
    competes); detection alone would give beta = +0.2..+0.6. Corrected beta: -0.8..-1.1 (all L), -1.3..-1.8 (main band).
E5. Galactic bulge (OGLE-III, 71,000 stars, ~uniformly old so mass nearly fixed) x Gaia XGBoost x 2MASS:
    beta = -0.42 +/- 0.05 just below the tip; LSP fraction 63% at [M/H]=-1.2 to 41% at +0.3, monotonic.
E6. Globular clusters (101 clusters, DR4 membership): LSP fraction 82% at [Fe/H] -2.5..-2.0, 43-61% at > -1.
E7. Asteroseismic check (APOKASC, Kepler field, log L 2.6-3.5, 1,367 giants, 112 LSP): with L, Teff and
    a nu_max-based mass fixed, [M/H] coefficient -2.9 +/- 0.9 (3 sigma); without Teff, mass absorbs it (-0.3 +/- 0.5).
E8. Reconciling the previous contrary report: Pawlak+2023 found LSP stars MORE metal-rich using Gaia DR3
    [Fe/H]. Same procedure, same stars: GSP-Phot gives +0.037, XGBoost -0.043, DR4 GSP-Spec strict -0.078.
    GSP-Phot reads LSP stars +0.03..0.045 dex too metal-rich and barely tracks true [M/H] in LPVs.

## Known tensions (do not just restate these; tell us if they are fatal)
T1. Magellanic Clouds (OGLE-III): raw LSP fraction is NOT higher in the SMC for the main band
    (odds ratio 0.6-0.9), though above the tip SMC > LMC (1.6). SMC O-rich giants have pulsation AND LSP
    amplitudes about half of the LMC's; correcting for missed low-amplitude LSPs makes SMC ~ LMC (obs/expected 0.92-1.10).
    Inside the LMC the [M/H] slope via XGBoost is even positive (but XGBoost errors at G~16 are comparable to the spread).
T2. Amplitude direction flips: field Milky Way low-Z -> LARGER amplitudes (-0.34 dex/dex); bulge and MCs
    low-Z -> SMALLER (+0.24..+0.47). We attribute the field sign to mass (low-Z field stars are old/light;
    in the LMC, pulsation-mass gives dlogit(LSP)/dlogM ~ -4.8, lighter = more LSP).
T3. Oxygen: at fixed [Fe/H], more [O/Fe] -> more LSP (+2.5 +/- 0.9), more [Mg/Fe] -> fewer (-1.9 +/- 0.9).
T4. The age-metallicity relation: in the field disc, low [M/H] = older = lighter. Our mass controls (FLAME, kinematics)
    are weak; the asteroseismic one is 3 sigma and Teff-dependent.

## What has already been rejected and why (do NOT propose these again)
Companion-as-clock (no astrometric wobble at 0.1x the minimum in DR4 epoch astrometry), dust-driven shell,
heated floating shell, pulsation-pacemaker/integer ratios (artefact), thermal-non-equilibrium chromospheric cycle
(pre-registered period-ratio test failed), "LSP = mass-loss pump".
