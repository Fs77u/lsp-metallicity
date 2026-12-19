# Pre-registration: does the tidal circularization cut-off period depend on metallicity at fixed Teff?

Written and committed **before any Gaia orbit, eccentricity or metallicity data were
downloaded** (only table/column names and two row counts were queried, see §7).
Date: 2026-12-17.  Thread: "連星の円化が金属量でずれるか検証".

## 1. Question

Short-period main-sequence FGK binaries are circular below a cut-off period Pcut.
Bashi, Mazeh & Faigler (2023, arXiv:2304.00043) found with Gaia DR3 SB1 orbits that
Pcut does not depend on age but falls linearly with Teff (6.5 d at 5700 K to 2.5 d at
6800 K).  We ask whether, **at fixed Teff**, Pcut also depends on metallicity [M/H].

* **H1 (convective-envelope tides):** Pcut is set by the convective envelope, whose
  mass, depth and turnover time change with [M/H] at fixed Teff.  Then
  gamma = d ln Pcut / d[M/H] has the sign and roughly the size given in §3.
* **H0 (Teff only):** gamma = 0.

## 2. Data (Gaia DR4, gea.esac.esa.int)

* Orbits: `gaiadr4.nss_two_body_orbit`, solution types SB1, AstroSpectroSB1,
  EclipsingSpectroSB1; 1 < P < 40 d.
* Exclusions: any star that also appears in `nss_multiple_orbits`,
  `nss_non_linear_spectro` (trend = outer companion), or `nss_resolved_pair`
  (as primary or secondary); parallax_over_error <= 5; K/sigma_K <= 5; missing e.
* Main sequence and temperature window: logg > 3.8 and 5500 <= Teff <= 6800 K,
  -1.5 <= [M/H] <= 0.6, all taken from the metallicity system in use.
* Two independent metallicity systems (each with its own Teff and logg):
  * **A, GSP-Spec** (`gaiadr4.ap_rvs`, RVS spectra): mh_gspspec_calib (else
    mh_gspspec), teff_gspspec, logg_gspspec; strict quality = first 13 characters of
    flags_gspspec all "0" (as in our LSP paper).
  * **B, XGBoost** (Andrae+2023, `external.xgboost_table1`, XP spectra + CatWISE).
  * GSP-Phot (`gaiadr4.ap_xp`) is reported only as a third, exploratory system.
* Circular = catalogue eccentricity < 0.05 (includes orbits forced to e = 0).

Scripts: `scripts/01_fetch_gaia.py` (download), `scripts/circ.py` (selection and
model, frozen with this document), `scripts/03_injection.py` + `sim_rv.py`
(measurement-bias simulation), `scripts/02_analysis.py` (to be written after this
commit; it may only call the frozen functions).

## 3. Model prediction (made before the data; `scripts/00_model_prediction.py`)

Main-sequence convective envelopes were integrated inward from the photosphere with the
MESA r12778 opacity/EOS tables and mixing-length theory, at fixed Teff, logg and mass,
for [M/H] = -1, -0.5, -0.25, 0, +0.25.  Two ways to turn envelope properties into Pcut:

* **Zahn equilibrium tide:** ln Pcut = (3/16) ln(M_env / tau_c) + const at fixed
  mass, radius and age.
* **Empirical mapping:** fit ln Pcut = a + b ln X(Teff) at solar [M/H] to the observed
  Bashi+2023 law, with X = envelope depth, envelope mass or M_env/tau_c, then apply it at
  other [M/H].

Predicted gamma = d ln Pcut / d[M/H] at fixed Teff (mean over 5700-6500 K):

| case (logg, mass factor, alpha_MLT) | Zahn | E: depth | E: M_env | E: M_env/tau_c |
|---|---|---|---|---|
| logg4.2_m1.0_a1.9 | -0.111 | +0.005 | -0.125 | -0.161 |
| logg4.35_m0.85_a1.9 | -0.096 | +0.036 | -0.120 | -0.167 |
| logg4.35_m1.0_a1.6 | -0.128 | -0.010 | -0.136 | -0.176 |
| logg4.35_m1.0_a1.9 | -0.096 | +0.036 | -0.119 | -0.167 |
| logg4.35_m1.0_a2.2 | -0.073 | +0.081 | -0.103 | -0.156 |
| logg4.35_m1.15_a1.9 | -0.096 | n/a | -0.118 | -0.166 |
| logg4.5_m1.0_a1.9 | -0.081 | +0.072 | -0.111 | -0.171 |

Mass-based predictions (Zahn, M_env, M_env/tau_c) all give **gamma_H1 = -0.07 to -0.18**:
metal-poor stars of the same Teff have more massive, slower convective envelopes in these
models (e.g. at 5900 K, M_env = 0.052 Msun at [M/H] = -1 vs 0.029 Msun at 0), so they
should stay circular out to longer periods.  The depth-based mapping gives a small
opposite slope, **gamma_H1d = -0.01 to +0.08**, because the fractional depth barely
changes with [M/H].  Caveat: the Zahn formula reproduces only 56% of the observed Teff
trend (ln Pcut(5700)/Pcut(6800) = 0.54 vs 0.96 observed), as is well known for
equilibrium tides.  Model table: `results/model_envelopes.csv`.

## 4. Statistical model

For each binary, P(circular) = c_lo + (c_hi - c_lo) * logistic((ln Pcut - ln P) / w),
with ln Pcut = a0 + a1 t + a2 t^2 + gamma [M/H], t = (Teff - 6000 K)/1000 K.
Free: a0, a1, a2, gamma, ln w, logit c_lo, logit c_hi.  Maximum likelihood; errors
from 200 bootstrap resamples of stars.  Fitted separately in systems A and B.

## 5. Bias controls (all pre-specified)

1. **Eccentricity measurement bias** (metal-poor stars have weaker lines, larger RV
   errors): injection-recovery with each real star's P, N_RV, K and per-epoch error,
   true gamma = 0 (`03_injection.py`, 10 repetitions).  The mean fitted gamma is
   gamma_fake; the reported result is gamma_corr = gamma - gamma_fake.
2. **Age / population:** repeat with thin-disc stars only (system A:
   alphafe_gspspec_calib < 0.1; system B: |z_max proxy| via |b| and tangential velocity
   < 50 km/s if alpha is missing).
3. **Hidden third bodies:** exclusion lists above; repeat with RUWE < 1.4.
4. **Companion light in the metallicity:** require the same sign in systems A and B;
   add log mass function as a covariate of ln Pcut in a robustness fit.
5. **Selection:** add G magnitude and distance as covariates of ln Pcut in a robustness
   fit; volume-limited (parallax > 2 mas) version.
6. **Teff scale:** systems A and B have independent Teff.

## 6. Decision rules

gamma_H1 (mass-based, primary) = -0.07 to -0.18; gamma_H1d (depth-based) = -0.01 to +0.08.

* **PASS (H1 supported):** gamma_corr < 0 at >= 3 sigma in **both** systems.
  "Strong pass" if both 95% intervals overlap [-0.18, -0.07].
* **FAIL (H1 rejected):** the 95% interval of gamma_corr lies entirely above -0.035
  (half the weakest H1 prediction) in both systems.  If it also lies below +0.02, the
  result is "gamma consistent with 0 (H0)"; if gamma_corr > 0 at >= 3 sigma in both
  systems within [+0.02, +0.16], it supports the depth-based variant H1d.
* **GREY:** anything else, including the two systems disagreeing.
* Robustness fits (§5, items 2-5) are reported; if any of them moves gamma_corr by more
  than its 1 sigma error, the verdict is downgraded by one step (pass -> grey,
  fail -> grey).

**Stop conditions (checked before gamma is looked at; the analysis script prints the
sample size, the bootstrap sigma of gamma and gamma_fake first):**
* fewer than 3000 stars in system A after cuts -> use the relaxed GSP-Spec flag
  (first 7 characters "0") and say so;
* bootstrap sigma(gamma) > 0.025 in both systems -> stop, report "not enough power"
  (needed to separate -0.07 from 0 at about 3 sigma);
* |gamma_fake| > 0.035 in a system -> that system is reported as "measurement bias too
  large" and cannot count toward pass or fail.

## 7. What was seen before this commit

Row counts only: 153,750 SB1 orbits with P < 20 d in DR4, of which 152,960 have a
mh_gspspec value and 112,635 have logg_gspspec > 3.8.  No eccentricities, metallicities
or Teff values were read.

## 8. Exploratory (not used for the verdict)

Red-giant binaries: does the critical separation in units of the stellar radius
(Dewberry & Wu 2025, arXiv:2501.13929) depend on [M/H]?
