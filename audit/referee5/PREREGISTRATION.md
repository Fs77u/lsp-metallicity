# Referee round 5 (third external report on version 3): pre-registration

Written 2026-12-19 ~03:30 UTC, **before any of the numbers below were computed**. The samples are rebuilt from the public
data with the audit code (`audit/REPRODUCIBILITY.md`); no result of the tests below has been looked at.

Samples: APOGEE DR17 main sample (audit fresh build, `base_cuts`, score_lpv>=3); SDSS-V DR19 stars not in the DR17 main sample
(`followup4/s1_dr19.py`; pre-registered flags and flag-free variant); GALAH DR4 (`followup3`) if the data host can be reached.
Model: logit P(LSP_dom) = alpha_j(M_Ks bins of 0.25 mag) + beta [Fe/H], as in the paper. Combination: inverse-variance mean.

## T1. Cool-star cut
Refit beta with T_eff > 3500 K and T_eff > 3700 K (survey's own T_eff) in each survey, and combine.
Rule: "robust" if the combined beta for T_eff > 3500 K is negative at >= 3 sigma; "weakened" at 2-3 sigma; "not robust" below 2 sigma.
T_eff > 3700 K is reported descriptively.

## T2. Non-cumulative pulsation-amplitude bins
A_puls = largest G semi-amplitude among published periods outside the Eq. 10 LSP region (0 if none).
Bins: A_puls = 0 (LSP-only), (0, 0.01), [0.01, 0.02), [0.02, 0.03), >= 0.03 mag. beta with the paper's dominant-period definition in each
bin and survey (descriptive; no pass/fail). Also beta in the same bins with log A_puls as a covariate where A_puls > 0.

## T3. Stars without an XP metallicity
(a) Reason for 2,541 vs 2,557 XP matches (183 vs 166 missing): compare the two XP columns (project table vs DR4 external.xgboost join).
(b) Compare XP-present vs XP-missing stars in G, BP-RP, RUWE, phot_bp_rp_excess_factor, |b|, a_dom, number of G epochs, [Fe/H], T_eff
(two-sample KS; report all p values, Bonferroni over the variables).
(c) Overlap of XP-missing stars with the top 1% |DFBETA| stars; beta of the full sample with both groups removed.
Descriptive; no pass/fail.

## T4. Combined value without duplicated stars
Remove stars present in more than one survey sample (keep each star once, in the survey with the smallest beta uncertainty) and
recompute the inverse-variance combination and the total N. Descriptive.

## T5. Cross-calibration of DR19 (and GALAH) with XP
For stars with XP metallicity: median and mean (XP - survey) for LSP and non-LSP stars at fixed M_Ks (regression of XP - survey on
LSP flag with M_Ks bins), and d[Fe/H]/dlog A_LSP among LSP stars. Flag a survey whose LSP offset differs from APOGEE's by > 2 sigma.

## T6. Anatomy of the DR19 flag cuts
(a) For the DR17 main sample, which DR19 cut removes each of the 1,076 stars (flag_bad, fe_h_flags, T_eff range, S/N, no DR19 spectrum);
distributions of [Fe/H], T_eff and LSP fraction in each group.
(b) For DR19 new stars, the stars added when the flags are dropped: counts, [Fe/H], T_eff, LSP fraction, and their influence on beta.
Descriptive.

## Not attempted in this round (time)
Catalogue-entry bias with external photometry (ASAS-SN/ZTF/OGLE), detection-efficiency correction of the globular clusters,
bulge DR4 vs OGLE dominant-period discrepancy, 3-D extinction map replacement. Listed as open in the response.

---
## Addendum (written 2026-12-19 ~04:05 UTC, before T7 was computed)

### T7. Globular clusters: control for pulsation amplitude
Sample: the globular-cluster LPVs of Sect. 4.7 (`results/stage2_massloss/gc_lpv_members.csv`: member, not ellipsoidal, finite [Fe/H]
and M_RP, M_RP < −2, score_lpv >= 3; 394 stars). Fetch their DR4 Fourier models from the Gaia archive and compute A_puls as in T2.
Model: logit P(LSP_dom) = M_RP bins (0.5 mag, merged to >= 15 stars, as `audit/referee3/r3_gc.py`) + beta [Fe/H]_Harris (+ covariates),
cluster bootstrap (500).
(a) main: add log10 max(A_puls, 0.003) and an indicator for A_puls = 0 as covariates.
(b) beta for A_puls < 0.02 mag and for A_puls >= 0.02 mag separately (A_puls = 0 stars excluded, as they are LSP by definition).
(c) descriptive: d log10 A_puls / d[Fe/H] for stars with A_puls > 0, at fixed M_RP.
Rule for (a): beta < 0 at >= 2 sigma (cluster bootstrap) -> "amplitude does not create the cluster slope"; |beta| < 1 sigma ->
"cluster slope explained by pulsation amplitude"; otherwise "grey".

---
## Addendum 2 (written 2026-12-19 ~04:50 UTC, after the external re-review of v4, before T8 and T9 were computed)

### T8. Wide-binary companions with an independent metallicity
Sample: the 37 pairs of `results/stage4_indep/wb_pairs_targets.csv` (version 1 selection, unchanged).
Companion metallicities, in this order of preference: GALAH DR4 [Fe/H] (flag_sp == 0 and flag_fe_h == 0), Gaia DR3 GSP-Spec [M/H]
with the first 13 flag digits all 0 ("strict", as in version 1). APOGEE/SDSS-V and LAMOST cannot be queried from this environment;
Zhang+2023 XP (VizieR) is unreachable. Gaia DR3 GSP-Phot [M/H] is fetched as an exploratory, known-biased photometric value only.
Rule: if >= 15 companions have a spectroscopic value, fit logit P(LSP_dom) = M_Ks bins + beta [Fe/H]_companion and compare with the
primary XP slope; otherwise report "not testable" with the counts, and list the companions that do have a value.

### T9. Propagation of XP scale distortions into the XP slope (proxy on the APOGEE sample)
The wide sample (stage3) is not available in this environment, so the propagation is simulated on the APOGEE sample (stars with both
APOGEE [Fe/H] and XP [M/H]), with APOGEE [Fe/H] taken as the truth Z.
(a) Empirical: slope of XP on APOGEE (ODR-free OLS of XP on Z) and the paired beta_XP / beta_Z for the same stars.
(b) Simulation: XP_sim = mean(Z) + s (Z - mean Z) + gamma (log10 A_dom - median log10 A_dom) + e, e ~ N(0, 0.11 dex),
for s in {1, 0.77, 0.57} and gamma in {0, -0.23, -0.29} (dex per dex), with A_dom the dominant amplitude of every star
(an amplitude bias acting on all variables, as measured in clusters). 200 noise draws each. Report F = beta(XP_sim) / beta(Z).
(c) Apply 1/F to the wide-sample beta = -0.441 +- 0.016 for each (s, gamma) and report the range.
Descriptive; no pass/fail. The text will state that this is a proxy, not a rerun of the wide sample.

---
## Addendum 3 (written 2026-12-19 ~05:10 UTC, after the "final independent re-review" of v4, before T10-T12 were computed)
All descriptive (no pass/fail); reported whatever the outcome.

### T10. Heterogeneity of the survey combination
Inputs: Table 1 values (APOGEE −0.36±0.11, GALAH −0.27±0.10 [de-duplicated], DR19 flag-free −0.55±0.11 / pre-registered −0.82±0.13).
Report for both sets: common-effect IVW, Cochran Q, I², DerSimonian–Laird τ² and random-effects mean with SE, Hartung–Knapp SE
(t with k−1 df), and the 95% prediction interval for a new survey (t_{k−2}; k=3 → 1 df).

### T11. Where the APOGEE signal sits relative to the Eq. 10 boundary (APOGEE 2,723 sample)
r = A_dom / (1e-7 P_dom^2.5) for every star. (a) β with LSP_dom redefined at f = 0.5 and 0.7 (check of the published −0.09).
(b) β comparing each r-band of LSP stars (r<0.25, 0.25–0.5, 0.5–1) against all non-LSP stars. (c) Among LSP stars at fixed M_Ks,
regression of log10 r on [Fe/H]. (d) Fraction of stars in each r-band that have a non-LSP period with amplitude > 0.5 A_dom
("competing pulsation"), and its regression on [Fe/H].

### T12. Luminosity coordinate and metallicity coupling (APOGEE 2,723 sample)
(a) M_Ks bins of width 0.15, 0.25, 0.5 mag on the fixed grid, and the 0.25 grid shifted by 0.125 mag.
(b) ΔK = M_Ks − (Z0 + s [Fe/H]) bins (0.25 mag), s ∈ {0, −0.3, −0.62, −0.9}, Z0 = −6.92.
(c) Error propagation: add Gaussian noise σ ∈ {0.05, 0.10} dex to [Fe/H] (200 draws), used either in the covariate only (M_Ks bins)
or in both the covariate and ΔK (s = −0.62); report the mean β and the ratio to the noise-free value.

---
## Addendum 4 (written 2026-12-19 ~05:13 UTC, before T13-T16 were computed). Descriptive; reported whatever the outcome.
### T13. Cluster-robust uncertainties (APOGEE 2,723; GALAH 1,399 if loadable): CR1 sandwich clustered on HEALPix level-5 pixels
(source_id // (2^35 * 4^7)); report SE ratio to the model SE.
### T14. Occurrence vs amplitude vs dominance (APOGEE 2,723): (a) logit P(lsp_any) on [Fe/H] at fixed M_Ks; (b) OLS log10 amp_lsp on
[Fe/H] at fixed M_Ks among lsp_any stars; (c) among lsp_any stars with A_puls > 0, logit P(lsp_dom) on [Fe/H], without and with
log10 A_puls.
### T15. ΔK null simulation (APOGEE): fit logit y ~ ΔK bins (tip slope −0.62, no [Fe/H] term), draw y from it (true β = 0),
add N(0, σ) to [Fe/H] for σ = 0.05, 0.10, 0.20, recompute ΔK from the noisy value, fit ΔK bins + β [Fe/H]_noisy; 200 draws.
Report mean spurious β and its spread.
### T16. Manski-type bounds on the parent-population slope (GALAH bright cool giants of x_galah_entry.py): entrants keep their
lsp_dom label from the GALAH sample; non-entrants set to (i) all 0, (ii) all 1, (iii) 1 for [Fe/H] above the median and 0 below,
(iv) the reverse. Report β for each.

---
## Addendum 5 (written 2026-12-19 ~07:06 UTC, before T17-T18 were computed; nothing of T17/T18 has been fitted)
Requested by the adversarial re-review of v4.11 (priorities 2 and 4). Same samples as Table 1: APOGEE 2,723 (apogee_from_project,
base_cuts, score_lpv>=3), GALAH 1,399 (h03_sample + galah_lpv arrays), DR19 new stars 3,112 flag-free / 2,927 with flags
(dr19_new_noflag_with_aspcap + lpv_cache_v10). Fixed M_Ks grid as in Table 1. Structural checks done before writing (no fits):
DR19 flagged = 185 (flag_bad 176, fe_h_flags != 0 14; fe_h_flags values 512, 768); XP available for 95% of unflagged and 92% of
flagged DR19 stars.

### T17. Probabilistic LSP classification (uncertainty of the dominant-period class)
For each star, the Fourier fundamentals (periods P_j, G semi-amplitudes A_j) are perturbed independently, log-normally:
A_j × exp(N(0, s_A)), P_j × exp(N(0, s_P)). In each realisation the dominant period is the largest perturbed amplitude and y = 1
if it satisfies Eq. 10 (A<0.35, A<1e-7 P^2.5). Primary setting s_A = 0.2, s_P = 0.1; sensitivity s_A ∈ {0.1, 0.3}, s_P = 0.05.
M = 200 realisations per setting and survey (seed 17). Stars whose unperturbed recomputed class differs from lsp_dom are counted and
kept with lsp_dom as the unperturbed label (reported).
Outputs per survey: (a) multiple-imputation β: mean over realisations, Rubin variance = mean(se^2) + (1+1/M) var(β);
(b) soft-label fit: p_i = fraction of realisations with y=1, fractional-response logit (same design), CR1 sandwich SE by star;
(c) fraction of stars with 0.05 < p_i < 0.95; (d) IVW and DerSimonian–Laird/Hartung–Knapp combination of (a) over the three surveys
(DR19 with flags = pre-registered sample; also flag-free).
Criterion (stated before computing): for APOGEE and for the pre-registered random-effects combination, the result is called
"stable" if the primary-setting (a) estimate is within 25% of the label-based β and its 95% interval excludes zero, "attenuated" if it
moves more than 25% towards zero, "strengthened" if more than 25% away from zero. Prediction: attenuated (most of the signal sits
near the boundary, T11).

### T18. Sensitivity of DR19 to the quality-flag choice
(a) β for: no flags; flag_bad only; fe_h_flags only; both (pre-registered). (b) Do the flags mark bad metallicities? Robust scatter
(1.4826 × MAD) of [Fe/H]_DR19 − XP for flagged vs unflagged stars, within T_eff bins (3200–3500, 3500–3800, 3800–4500 K), and
overall after removing the median per bin. Rule fixed now: ratio flagged/unflagged > 1.5 → "flags mark bad [Fe/H]; the flagged
(pre-registered) DR19 value is preferred"; < 1.2 → "flags do not mark bad [Fe/H]; the flag-free value is preferred"; otherwise
"undecided". Same for the median offset (|Δmedian| > 0.15 dex counts as marking bad [Fe/H]). (c) β for the flag-free sample with the
flagged stars' [Fe/H] replaced by XP + (median DR19−XP offset of unflagged stars in the same T_eff bin); stars without XP dropped.
(d) β for flag-free with LSP × flagged interaction reported (repeat of the +1.14 test on this sample). (e) Leave-one-flag-value-out:
β when only flag_bad stars with T_eff < 3500 K, or only those ≥ 3500 K, are removed.
All results reported whatever the outcome; T17-T18 are exploratory relative to the original APOGEE pre-registration.
