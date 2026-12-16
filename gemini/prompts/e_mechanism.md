{{include:prompts/pillar_brief.md}}

# Your task now: propose PHYSICAL MECHANISMS (ideation + self-critique)

The observational "pillar" above is taken as established. We now need the physics: WHY does a lower
metallicity make LSPs more frequent at fixed luminosity and mass? Every constraint below is measured by us.

## Constraints a mechanism must satisfy (or explicitly explain away)
O1 Occurrence: at fixed L (and mass) LSP fraction rises toward low [M/H]; logit slope ~ -0.4 (APOGEE) to -1 (bias-corrected); strongest just below/at the RGB tip, ~0 one to three mag below the tip, weak (-0.1..-0.3) on the bright AGB; keeps rising down to [Fe/H] = -2.5 in globular clusters (82%).
O2 Mass: within one galaxy (LMC/SMC, fixed Z) lighter stars (pulsation-mass proxy) show LSP MORE often (dlogit/dlogM ~ -3 to -5) and larger pulsation AND LSP amplitudes.
O3 Amplitude at fixed mass: in the bulge and LMC-vs-SMC, metal-poor stars have SMALLER pulsation and LSP amplitudes (+0.25..+0.47 dex/dex). So low Z = "LSP more often, but smaller".
O4 Clock: P_LSP / P_pulsation ~ 9 and does NOT depend on [M/H] (slope +0.02 +/- 0.02). LSPs are not phase-locked to pulsation (no integer ratios).
O5 Dust: the mid-IR excess attributable to the LSP does not depend on [M/H]. Some strong LSPs have no dust at all.
O6 Mostly intrinsic: Gaia epoch astrometry and RVs rule out co-orbiting companions for >~90% of LSPs.
O7 Conditioning on pulsation amplitude, period and colour does not remove the metallicity effect.
O8 Carbon stars go the other way (LMC 55% -> SMC 43%).
O9 APOGEE: at fixed [Fe/H], higher [O/Fe] slightly MORE LSP, higher [Mg/Fe] slightly less (weak, 2.5 sigma); electron-donor abundance is indistinguishable from [Fe/H].
O10 A thin optically-thin upper-atmosphere "thermostat" (radiative cooling by H-minus / metal lines) is ruled out: cooling time/period is 10^-2.5..10^-3.5 in MARCS models, far too fast to set the occurrence.
O11 Linear non-adiabatic l=1 oscillatory-convective modes (Saio+2015 type) in our solver: growth rate barely depends on Z (dlog eta/dlogZ ~ +0.04, wrong sign).

## Already rejected (do NOT re-propose or rephrase these)
dust-driven floating shell; heated shell; companion + dust cloud; companion clock; thermal-non-equilibrium limit cycles in the chromosphere (one- and two-stage); radiative "thermostat" layer; pulsation beat (Fadeyev) because the beat period would be hypersensitive to Z, contradicting O4; mode competition with radial pulsation (contradicts O2); molecular (H2O/oxygen) cooling (contradicts O9); population/age mixture (at fixed [M/H] thin/thick disc/halo give the same rate).

## What to deliver
Give 6-8 DISTINCT mechanism hypotheses. For EACH:
1. One-paragraph physical picture (which layer, which physical quantity depends on Z, how it sets occurrence).
2. An order-of-magnitude estimate, in a TABLE, of how strongly occurrence changes per dex in Z. Show the
   scaling law and the numbers. Do not multiply by ln10 twice; state units.
3. A pass/fail table against O1-O11 (pass / fail / unclear, one-line reason each).
4. ONE falsifiable prediction testable with data we already have: Gaia DR4 (LPV catalogue periods/amplitudes, RV time-series amplitudes, epoch astrometry, astrometric_excess_noise, XP spectra, BP/RP amplitudes), APOGEE DR17 abundances/Teff/logg, OGLE-III LMC/SMC/bulge light curves, AllWISE, 2MASS, globular clusters. State the expected sign and size, and what result would kill the hypothesis.
5. Is it already published? Name papers only if you are confident; say "not sure" otherwise.
Then rank the hypotheses by (probability of being right) x (testability with our data), and finally write
the strongest objection you can think of against your own top-ranked hypothesis.
