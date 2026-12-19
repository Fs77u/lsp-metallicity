# Pre-registration, round 22 (written after round 21, before any round-22 computation)

Known (round 21): relative to Gaia RVS ANN, APOGEE [Fe/H] falls with pulsation amplitude: APOGEE field −0.39 ± 0.02 (2,064),
MC −0.17 ± 0.05 (1,060); ANN itself shows little amplitude dependence (field −0.07 ± 0.03, MC −0.06 ± 0.05, within GC
+0.13 ± 0.09). Within GCs, where the true metallicity is fixed, APOGEE alone gave −0.32 ± 0.17 (round 4). The round-21 H46
verdict was "mixed" by its rule; no blind replication at the discovery threshold exists yet (MC z = −3.22 vs 3.23).
Counted only: 1,302 APOGEE DR17 LPVs (DR4 score ≥ 3, not MC, A_puls > 0, FE_H_FLAG = 0, with ANN) were never used in any
sample of this study or of v4 (they fail the parallax/M_Ks, carbon, S/N, Teff or log g cuts); 252 of them are flagged
ellipsoidal.

## H47 APOGEE (ASPCAP) under-reads the metallicity of strongly pulsating giants relative to Gaia RVS ANN — blind replication
Sample: those 1,302 stars minus ellipsoidal candidates (ell = True) and minus carbon stars ([C/Fe] − [O/Fe] > 0.2).
Their parallaxes are poor, so luminosity enters through the period: y = FE_H − mh_gspspec_ann ~ (BP−RP)_0 (E(B−V) =
A_K/0.36) + log10 P_puls + log10 A_puls; bootstrap by star (1,000). Secondary: + TEFF (ASPCAP) as covariate.
- DISCOVERY if the log A_puls coefficient < 0 at |z| > 3.25 (42 tests, two-sided p < 0.05/42) in this never-used sample.
  Worded as: "ASPCAP [Fe/H] of LPVs decreases relative to Gaia RVS (ANN) metallicities by b dex per dex of pulsation
  amplitude; replicated blind in APOGEE stars not used to find it". Not claimed: which of the two scales is wrong, although
  the within-cluster tests (ANN +0.13 ± 0.09 at fixed true metallicity; APOGEE −0.32 ± 0.17) point to APOGEE.
- Refuted if the coefficient ≥ 0.
