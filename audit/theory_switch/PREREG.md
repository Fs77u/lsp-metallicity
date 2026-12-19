# Pre-registration: does the metallicity dependence of LSPs switch off in strongly pulsating giants?

Written 2026-12-19, 04:05–04:25 UTC, **before any of the quantities below were computed**. Frozen by git commit on branch
`claude/lsp-theory-prereg` of Fs77u/lsp-metallicity (commit hash and push time are recorded in `PREREG_FREEZE.txt`).
Nothing in `lsp-v4/` or on the v4 branch is changed by this work.

## 0. What is already known (and therefore NOT a new test)
From v4 (`audit/referee5/REPORT.md`, T2): with y = "the dominant Fourier period is an LSP (Eq. 10)", the slope beta of
logit P(y) on [Fe/H] is negative for pulsation semi-amplitude A_puls < 0.03 mag and ~0 or positive for A_puls >= 0.03 mag,
in GALAH DR4 and SDSS-V DR19 alike. T5 also gave, over *all* LSP stars, d[Fe/H]/dlog A_LSP < 0.
Also already seen (v4 thread, relayed 04:02 UTC, before this file was frozen): in globular clusters, once pulsation amplitude
is matched, the "metal-poor clusters have more LSPs" trend disappears and reverses (metal-rich cluster stars pulsate more
strongly, hiding their LSPs), whereas in the field (GALAH, DR19) amplitude matching keeps or strengthens the trend. That cluster
result is consistent with artefact D for clusters; the field/cluster difference is unexplained and is not tested here.
Re-finding the dominance switch in the same data would be circular. The 0.03 mag split below was suggested by those numbers;
this is stated openly. The new content is (i) the decomposition of the dominance effect into its two halves, (ii) a
selection-effect simulation fixed in advance, (iii) a threshold-free interaction version, and (iv) a hold-out survey (APOGEE)
on which no T2-type number has been computed.

## 1. Hypothesis (H-switch)
"The metallicity dependence of LSPs is a property of giants whose outer envelope is NOT dominated by strong self-excited radial
pulsation. When radial pulsation is strong (A_puls >= 0.03 mag), the LSP no longer depends on [Fe/H]."

Physical motivation (to be argued, not tested here): (a) Trabucchi et al. (2021) tie the change from small-amplitude red giants
(stochastically driven) to semi-regulars (self-excited pulsation) to the onset of mass loss, dust and LSPs. (b) In the
oscillatory-convective-mode picture (Saio et al. 2015) the LSP lives in the outermost non-adiabatic layers where radiative flux
competes with convection, i.e. where opacity (metallicity) matters most; strong radial pulsation (shocks, extended atmosphere)
would set the state of those layers instead. (c) In the dusty-companion picture (Soszynski et al. 2021) strong pulsation
raises mass loss and dust supply, which could saturate a metallicity-limited dust budget. (a)–(c) all allow a switch; the tests
below do not distinguish between (b) and (c).

Competing explanations that can make the same dominance pattern without any LSP physics:
- **D (dominance artefact):** metal-poor giants pulsate more weakly at fixed M_Ks, so their LSP wins the "largest amplitude"
  contest more often. Predicts: log A_puls rises with [Fe/H]; the LSP amplitude itself need not depend on [Fe/H].
- **M (masking/selection):** in strongly pulsating stars only large LSP amplitudes are detected by the Fourier model, which
  truncates and flattens any amplitude–[Fe/H] relation there. Predicts: the S-regime slope equals what a no-switch model gives
  after the same truncation (simulation S1).

## 2. Data (fixed)
- GALAH DR4: `inputs/h03_sample.parquet` (1,399; y, FE, MKs, teff) + Gaia DR4 LPV Fourier rows `inputs/galah_lpv.parquet`
  (re-fetched 2026-12-19 04:01 UTC with the query of `audit/followup3/h02_lpv_lookup.py`).
- SDSS-V DR19 new stars, flags NOT applied (primary DR19 sample, as in v4's combined value):
  `inputs/dr19_new_noflag_with_aspcap.parquet` (3,112) + `inputs/lpv_cache_v10.parquet`.
  The pre-registered-flags variant (flag_bad==0 and fe_h_flags==0) is reported as secondary.
- The 15 GALAH–DR19 duplicate stars are removed from DR19 (v4 T4 rule).
- **Hold-out:** APOGEE DR17 main sample (audit `build_fresh.parquet`, base_cuts, score_lpv>=3). Not available in this session
  (33 MB file, data.sdss.org unreachable). To be run later by the 天文 channel with the same script and the same rules, and
  reported separately as the confirmatory test.

Per star, from `split_fourier` (fundamentals only): LSP components = Eq. 10 region (A<0.35, A<1e-7 P^2.5).
A_LSP = largest LSP semi-amplitude (missing if none). A_puls = largest non-LSP semi-amplitude (0 if none).
has_LSP = A_LSP present.

Regimes (fixed): **W** = 0 < A_puls < 0.03 mag; **S** = A_puls >= 0.03 mag; **L0** = A_puls = 0 (LSP only; reported, not in tests).
M_Ks control: dummies on the fixed 0.25 mag grid from -9.0 to -4.5 (as `t_common.EDGES`).
Uncertainties: OLS with HC1 (robust) errors; logit as in `t_common.beta`. Survey combination: inverse-variance mean of
GALAH and DR19 (no flags). sigma below means the combined estimate divided by its combined error.

## 3. Tests
**P1 (main, LSP amplitude).** Among stars with has_LSP: log10 A_LSP ~ M_Ks bins + [Fe/H], separately in W (gamma_W) and
S (gamma_S). Also, among has_LSP stars with A_puls > 0: log10 A_LSP ~ bins + [Fe/H] + log10 A_puls + [Fe/H] x log10 A_puls
(interaction coefficient kappa; threshold-free).

**S1 (selection simulation, fixed now).** Detection threshold t(A_puls): split has_LSP stars with A_puls > 0 (both surveys
pooled, no [Fe/H] used) into 8 equal-count bins of log A_puls; t = 5th percentile of A_LSP in each bin, linearly interpolated
in log–log, held constant beyond the end bins. Latent model fitted in W by truncated-normal maximum likelihood with each star's
own threshold: log A_LSP* = a(M_Ks bin) + g [Fe/H] + e, e ~ N(0, s). For every S star (with or without a detected LSP), draw
log A_LSP* from this W model using its own M_Ks and [Fe/H]; keep draws above t(A_puls); fit the P1 OLS. 500 repetitions per
survey give gamma_S^sim (mean and spread). Observed minus simulated, combined over surveys, in units of the combined
uncertainty (observed robust error and simulation spread added in quadrature).

**P2 (artefact D).** Among A_puls > 0 stars: log10 A_puls ~ bins + [Fe/H] (delta), in W, S and all.

**P3 (LSP incidence).** logit has_LSP ~ bins + [Fe/H], in W and S (A_puls > 0 stars only; L0 has has_LSP = 1 by definition).

**P4 (robustness, same rules).** P1 restricted to M_Ks bins that contain >= 20 has_LSP stars in BOTH W and S of the same
survey (common support), and P1 on the DR19 flags variant.

## 4. Decision rules (fixed now)
For P1, with combined GALAH + DR19 (no flags):
- **SUPPORTED** if gamma_W < 0 at >= 3 sigma, AND gamma_S - gamma_W > 0 at >= 2 sigma, AND gamma_S exceeds gamma_S^sim by
  >= 2 sigma (the switch is not reproduced by masking).
- **MASKING EXPLAINS IT** if gamma_W < 0 at >= 3 sigma but |gamma_S - gamma_S^sim| < 2 sigma.
- **NO SWITCH IN THE LSP ITSELF (H-switch falsified for amplitude)** if gamma_S - gamma_W < 1 sigma (the two regimes agree),
  or gamma_W is not negative at >= 2 sigma.
- Anything else: **INCONCLUSIVE**, reported as such.
P2: artefact D "contributes" if delta (all A_puls > 0) > 0 at >= 3 sigma combined; "ruled out as the main cause" if
delta < 1 sigma or negative.
P3: reported with the same 2-sigma difference criterion (gamma replaced by the logit slope); descriptive.
P4: a SUPPORTED verdict is called "robust" only if gamma_S - gamma_W keeps the same sign and >= 1.5 sigma in both P4 variants.
APOGEE hold-out (later): the same four rules; the hypothesis counts as confirmed only if APOGEE alone gives
gamma_S - gamma_W > 0 at >= 2 sigma with gamma_W < 0 at >= 2 sigma.

## 5. What will not be done
No other regime boundaries, no other amplitude definitions, no re-binning, no extra covariates beyond those above, no dropping
of stars after seeing results. Any further analysis will be labelled exploratory in the report.
