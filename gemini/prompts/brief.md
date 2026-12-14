# Briefing: Long Secondary Periods (LSPs) in red giants — state of our project (2026-12-14)

Background. About 30–50% of luminous red giants (upper RGB and AGB) show, besides their
ordinary radial pulsation (P_puls ~ 20–200 d), a much longer brightness variation (P_LSP ~
200–1500 d, "sequence D" in the period–luminosity diagram). Its origin is unknown. Recent work
(Soszyński+2021; Goldberg+2024) favoured a dusty low-mass companion; Gaia DR4 (released
Dec 2026; LPV catalogue Mowlavi+2026 arXiv:2612.06074) now gives epoch photometry, RVs and
astrometry for ~10^6 LPVs. Li & Wang (arXiv:2612.07955) and Kołaczek-Szymański+ (arXiv:2612.15654)
argue against the companion model with DR4 (no astrometric wobble; colour/temperature change of
~55 K over the LSP cycle; Ca II chromospheric modulation; LSP phase jitter ~0.075 cycle).

## Our own observational results (Gaia DR4, all from our analysis code)

O1. At fixed luminosity, metal-poor LPVs show LSPs more often: logistic slope beta = -0.57 per dex
    in [M/H] (7.5 sigma, 14,107 stars, XGBoost/XP metallicity trained on APOGEE); same sign with
    strictly-flagged GSP-Spec [M/H] (-0.42, 2.2 sigma). Survives controls for FLAME mass, age,
    tangential velocity, dust (dust-free stars only: -0.85, 6.9 sigma).
O2. The effect is concentrated on the upper RGB / early AGB (-3.8 < M_RP < -2: beta = -0.88 +/- 0.09);
    for M_RP > -2 beta ~ 0; on the AGB proper (M_RP < -3.8) beta = +0.58 +/- 0.45 (n = 315, not significant).
O3. LSP amplitude is larger at low metallicity: d log10 A_LSP / d[M/H] = -0.34 +/- 0.02 (18 sigma).
O4. Magellanic Clouds, lower AGB: LSP fraction SMC > LMC (odds ratio 1.42, 6.9 sigma; 2.70 for O-rich only).
    Carbon stars go the other way (LMC 55% vs SMC 43%).
O5. Globular clusters (101 clusters, DR4 membership): LSP fraction keeps rising to the lowest
    metallicities ([Fe/H] -2.5..-2.0: 82%; > -1: 43–61%). No drop below [Fe/H] = -1.5.
    LSP fraction does NOT increase with the cluster's measured RGB mass loss (Tailo+2020); if anything decreases.
O6. Mid-IR excess: at fixed luminosity, colour and pulsation amplitude, LSP stars have
    E(Ks-W3) = +0.065 mag more (15 sigma), proportional to LSP amplitude. But the LSP-related excess
    does NOT depend on metallicity (interaction term -0.008 +/- 0.019).
O7. The ratio P_LSP / P_puls (median ~9 for first-overtone pulsators at -3.8 < M_RP < -2) is
    independent of metallicity: d log10(P_LSP/P_puls)/d[M/H] = +0.02 +/- 0.02.
O8. A claimed excess of near-integer P_LSP/P_puls ratios in OGLE-III (~10 sigma) is an artefact of
    catalogue period determination; refitting light curves removes it and Gaia DR4 (360k ratios)
    shows none. Integer locking fraction < ~2%. The LSP clock is not phase-locked to pulsation.
O9. Pre-registered test P2 (passed): adding an LSP-amplitude threshold makes the metallicity slope
    steeper monotonically: all detected -0.84, 25th pct -1.52, median -1.82, 75th pct -2.27.
    (A "growth-rate" model predicts the slope independent of threshold — rejected.)
O10. Fraction of LSP stars whose RV varies on the LSP period: 35% vs 27% in controls (tentative).

## Hypotheses we have rejected or demoted (and why)

R1. Binary companion with dusty cloud as the clock: RV semi-amplitude ~3.5 km/s fixes the giant's
    orbit a = K P / 2pi independent of companion mass, implying 0.06–0.4 mas wobble at 0.5–1 kpc that
    DR4 does not see; also needs 0.06–0.12 Msun companions excluded by Li & Wang.
R2. Dust-driven floating shell (dust radiation pressure lifts a shell; metal-poor = less dust):
    predicts wrong sign of beta on the upper RGB, and LSP amplitude proportional to Z (observed opposite).
R3. Non-dust (shock/chromospheric) heated floating shell as the clock: period scatter 27–100% per
    cycle (observed stable over 30–50 cycles), shell speeds 35–100 km/s (observed 3.5), needs ~70,000 K.
R4. Pulsation pacemaker / integer-ratio synchronization: killed by O8.
R5. Thermal-non-equilibrium (chromospheric condensation/evaporation) limit cycle with metal-line
    cooling as brake: pre-registered prediction P1 (period ratio decreasing with [M/H], slope -0.4)
    failed (observed +0.02 +/- 0.02).
R6. "LSP is a mass-loss pump": globular cluster mass loss does not track LSP fraction (O5).

## Current front-runner (ours)

A non-radial "oscillatory convective mode" in the sense of Saio+2015 (period fixed by stellar
structure, independent of metallicity) whose nonlinear saturation amplitude is limited by
metal-dependent radiative losses (loss proportional to Z^gamma, gamma ~0.8–1). Consequences:
intrinsic occurrence is metallicity independent; saturation amplitude ~ Z^-1/2 so metal-rich LSPs
fall below detection, producing O1, O3, O7, O9. Known problems: Saio's predicted periods are too
short for mixing length alpha = 1.9; DR4 limits on photocentre dipole motion (Li & Wang) allow only
weak l=1 components for LSP amplitudes > 0.1 mag; the specific microphysics of "metals set the
saturation" is not worked out; carbon stars (O4 reverse) and the AGB positive slope (O2) are not explained.
