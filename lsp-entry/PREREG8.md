# PREREG8 — round 7: is it just mass? (the decisive comparison with the Kepler granulation scaling)

Written 2026-12-19 after PREREG7 (single-looking faint giants keep −0.043 ± 0.006, 57% of the full slope; the RV-variable fraction
does not depend on [Fe/H] here) and before any number below was computed. Frozen by sha256 + time in PREREG8_FREEZE.txt.
K becomes 21 (adds R14, R15); discovery level |z| > 3.03.

## Idea
Kepler scaling relations (Corsaro et al. 2017; Tayar et al. 2019) give the granulation amplitude as a function of nu_max (≈ log g and
Teff), mass and [Fe/H]; a lower mass gives a larger amplitude, and a higher [Fe/H] gives a larger amplitude. Metal-poor field giants are
older and therefore less massive at fixed log g, so they could vary more because of mass alone. Adding mass decides between
"consistent with Kepler" and "Gaia sees the opposite metallicity dependence".

## Data: GALAH DR4 mass and age (isochrone-based, mainstartable columns "mass", "age"), fetched after this freeze, for the same giants.
## R14 (MAIN): PREREG7 R11 model (faint single-looking giants −3.5 <= M_Ks < −2.5, + log g + Teff) plus log10(mass).
Kepler predicts slope > 0 once mass is in. Rules: slope < 0 with z < −3.03 → "Gaia contradicts the Kepler granulation–metallicity
scaling at fixed mass, log g, Teff" (a candidate discovery; needs replication, see R15); slope > 0 with z > 3.03 → "consistent with
Kepler: the negative raw slope is a mass effect"; otherwise "unclear".
## R15 (replication, independent stars and methods): the same model on sample X with FLAME mass (gaiadr4.ap_xp.mass_flame),
Andrae log g/Teff/[M/H], RUWE < 1.2 (RV-scatter cut where available). Replication if z < −1.645 (for a negative R14).
Also reported (descriptive): R14 with log10(age) instead of mass; R14 on all faint giants (not only single-looking).
