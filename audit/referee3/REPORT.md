# Referee round 3: checks requested by the external referee report (verdict "reject")

Pre-registration: `PREREGISTRATION.md` (commit 153dd93, pushed before any R1–R6 number was computed).
Scripts: `r_surveys.py` (R1, R2, R4, R5, R6 on the three spectroscopic surveys), `r3_gc.py` (R3, globular clusters).
Results: `results/r.json`, `results/r3.json`. Work data are those of `audit/followup5` (not in the repository; see that report).
Samples: APOGEE DR17 2,724 stars, GALAH DR4 1,399, SDSS-V DR19 new stars without quality flags 3,112.
"Combined" means the inverse-variance mean of the three surveys.

Note on the baseline: `r_surveys.py` builds M_Ks bins from the data minimum, not from the fixed grid used in the paper. So its APOGEE
baseline is −0.379 ± 0.114, not the paper's −0.359. Bin placement therefore moves β by about 0.02.

## Summary of verdicts

| check | referee point | pre-registered verdict | consequence for the paper |
|---|---|---|---|
| R1 luminosity definition | 7 | **does not create the effect** | add as robustness (Sect. 4.3) |
| R2 amplitude cuts (Berkson) | 4 | **cuts can create a large part of it** | remove "steepens among quiet stars" as evidence |
| R3 globular clusters | 6 | **fragile** | weaken to "consistent with", give the score-1 decomposition |
| R4 parallax cuts | 8 | **selection, not dilution** | correct the "errors dilute the slope" sentence |
| R5 SIMEX | 8 | descriptive: negligible | one sentence |
| R6 spurious periods | 5 | exploratory: effect remains | one sentence |

## R1. Luminosity definition

| variant | APOGEE | GALAH | DR19 | combined |
|---|---|---|---|---|
| (a) M_Ks bins | −0.38 ± 0.11 | −0.30 ± 0.10 | −0.56 ± 0.11 | −0.41 ± 0.06 |
| (b) ΔK, s = −0.4 | −0.42 ± 0.12 | −0.32 ± 0.10 | −0.55 ± 0.11 | −0.42 ± 0.06 |
| (b) ΔK, s = −0.62 (published) | −0.45 ± 0.12 | −0.35 ± 0.10 | −0.56 ± 0.12 | −0.44 ± 0.07 |
| (b) ΔK, s = −0.8 | | | | −0.46 ± 0.07 |
| (c) M_bol (Bessell & Wood BC_K) | | | | −0.42 ± 0.06 |
| (d) cubic spline in M_Ks | | | | −0.39 ± 0.06 |
| (e) APOGEE, ΔK from XP [M/H] | −0.53 ± 0.13 (same stars in M_Ks bins: −0.50 ± 0.12) | | | |

Every variant stays at ≥ 6σ combined. Fixing M_Ks instead of ΔK does not create the slope; if anything, ΔK bins make it slightly steeper.
Variant (e) removes the shared measurement error between the bin variable and the covariate and leaves β unchanged.

## R2. Berkson-type bias of amplitude cuts

The null keeps the observed amplitude–metallicity relations of LSP and non-LSP stars separately but makes LSP status independent of [Fe/H].

| cut | observed combined | null mean | null 95% range |
|---|---|---|---|
| A_dom < 0.02 mag | −0.48 ± 0.11 | −0.53 | [−0.74, −0.28] |
| A_dom < 0.03 mag | −0.64 ± 0.09 | −0.31 | [−0.47, −0.13] |
| A_dom < 0.05 mag | −0.70 ± 0.08 | −0.16 | [−0.30, −0.02] |

**Verdict: "cuts can create a large part of it"**, because the null mean exceeds 50% of the observed value at the 0.02 cut. The referee is
right on this point. The "steeper slope among small-amplitude stars", used in v1 and v2 as evidence against a variability bias, cannot be
used as such. At < 0.02 mag the entire observed slope is reproduced by a population with no metallicity dependence. At 0.03–0.05 mag an
excess over the null of −0.3 to −0.5 remains.

Narrow bins of A_dom, observed (combined) vs null mean:

| bin (mag) | observed | null |
|---|---|---|
| [0.005, 0.01) | +0.50 ± 0.43 | −1.19 |
| [0.01, 0.02) | −0.61 ± 0.12 | −0.38 |
| [0.02, 0.03) | −0.87 ± 0.16 | +0.08 |
| [0.03, 0.05) | −0.63 ± 0.15 | +0.25 |
| [0.05, 0.10) | +0.29 ± 0.16 | +0.52 |

## R3. Globular clusters

All uncertainties come from a cluster bootstrap.

| variant | stars / clusters | β |
|---|---|---|
| score ≥ 3 (paper) | 394 / 101 | −1.04 ± 0.24 |
| score ≥ 2 | 550 / 110 | −0.72 ± 0.17 |
| score ≥ 2 + score-1 with a period | 680 / 111 | −0.56 ± 0.17 |
| all members (score ≥ 1) | 2,243 / 133 | +0.26 ± 0.17 |
| score ≥ 3 + score-1 without a period | 1,957 / 133 | +0.06 ± 0.24 |
| score ≥ 3, ΔK bins (2MASS, A_K = 0.31 E(B−V)) | 379 / 101 | −1.06 ± 0.24 |
| without ω Cen, M54, NGC 6388, NGC 6441, Terzan 5 | 329 / 96 | −0.94 ± 0.25 |
| leave-one-cluster-out range | | −1.14 to −0.98 |
| r > 1 r_h | 244 / 79 | −0.95 ± 0.33 |
| r > 2 r_h | 121 / 49 | −0.59 ± 0.48 |

**Verdict: "fragile"**, because (d), r > 2 r_h, is not at 2σ. The point estimate moves by about 1σ. The standard error grows from 0.24 to 0.48,
roughly as expected from the drop from 394 to 121 stars (0.24 × √(394/121) = 0.43), so this is mostly a loss of power. The rule still
says fragile.

**Sign flip when score_lpv = 1 is added.** Score-1 members without any catalogue period make up 61–74% of the members in every [Fe/H] bin.
They are non-LSP by construction (no period, so no LSP can be assigned). Their share rises toward low metallicity (logistic slope of
P(score-1 without period | member) on [Fe/H]: −0.76 ± 0.25). Adding them therefore adds non-LSP stars preferentially at low [Fe/H] and
reverses the sign. Score-1 stars *with* a period behave like the rest: adding them gives −0.56 ± 0.17. The flip comes from stars about
which the catalogue says nothing about LSPs, not from a change in the LSP fraction. P(score ≥ 3 | member) itself has a slope of
+0.42 ± 0.28 (1.5σ).

**Fig. 5 star count.** The binned figure used bin edges −2.5 to −0.3. Seven stars in four clusters with [Fe/H] > −0.3 (NGC 6528,
NGC 6553, Pal 10, Terzan 5) fell outside the bins, which gives 387/97 instead of 394/101. The regression always used all 394 stars.
The last edge is now 0.0 (`scripts/stage4_indep/06_gc_recheck.py`, `paper/make_figures.py`); the figure shows 394/101.

## R4. Parallax cuts

| cut | n | β (APOGEE) | median d | median M_Ks | median [Fe/H] |
|---|---|---|---|---|---|
| ϖ/σ > 5 | 2,724 | −0.38 ± 0.11 | 8.15 kpc | −6.97 | −0.55 |
| ϖ/σ > 10 | 1,841 | −0.53 ± 0.15 | 6.91 kpc | −6.81 | −0.53 |
| ϖ/σ > 20 | 713 | −0.67 ± 0.25 | 5.08 kpc | −6.51 | −0.43 |

Degrading the parallaxes of the ϖ/σ > 10 stars to the noise level of the 5–10 stars gives a mean β of −0.52 (sd 0.05). That reproduces
4.5% of the change between the cuts. **Verdict: "selection, not dilution."** Stricter parallax cuts select nearer, fainter and more
metal-rich stars, so the steeper slope cannot be read as the "true" value. The pre-registered d < 2 kpc comparison could not be done:
only one star in each sample is within 2 kpc.

## R5. SIMEX

With assumed per-star [Fe/H] errors of 0.05 dex nothing changes (APOGEE −0.379 → −0.378). With 0.10 dex: APOGEE −0.38 → −0.42,
GALAH −0.30 → −0.32, DR19 −0.56 → −0.59. Attenuation by [Fe/H] errors is at most about 10%.

## R6. Spurious Gaia periods (exploratory)

Removing stars whose dominant period lies within 3% of 1 yr, 1/2 yr, 1/3 yr or multiples of 62.97 d removes 383, 228 and 380 stars.
APOGEE goes to −0.30 ± 0.13, GALAH to −0.24 ± 0.11, DR19 to −0.53 ± 0.11; combined −0.36 ± 0.07.

## Other threads used in v3

- `audit/kepler_dnu/`: the Kepler β = −2.9 is driven by adding ASPCAP Teff, not by mass. With Δν masses it goes +0.17 → −3.62 when
  Teff enters, and the Δν mass itself has no effect. Pre-registered verdict "runaway confirmed", so −2.9 is dropped as evidence.
- `audit/bulge_band/`: the OGLE I-band +0.24 vs Gaia G −0.22 difference comes from how luminosity is controlled (ΔK vs fixed M_K),
  not from the band. At fixed M_K, OGLE gives −0.14 ± 0.02, the same sign as Gaia. The Appendix C sentence on the bulge is removed.
