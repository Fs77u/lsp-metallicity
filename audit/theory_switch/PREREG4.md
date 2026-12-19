# Pre-registration 4: five new hypotheses on what metallicity does to LSPs

Written 2026-12-19 ~04:35 UTC, **before any quantity below was computed**. Only data availability was checked beforehand:
the 天文 library WISE table (`anomaly-data/lpv_allwise.csv.gz`: source_id, w1mpro, w3mpro, w3sigmpro, k_m_2mass, cc_flags)
contains 587 GALAH, 901 DR19 and 666 APOGEE sample stars; Gaia RV amplitudes exist for 587 GALAH LPV rows.
Frozen by commit on branch `claude/lsp-theory-prereg` (hash/time in `PREREG4_FREEZE.txt`).

## Common set-up (fixed)
- Samples: GALAH DR4 (1,399), SDSS-V DR19 new stars without flags (15 GALAH duplicates removed), APOGEE DR17 main sample
  rebuilt as in RESULTS.md (2,723). Loaders of `switch_test.py`.
- **Metallicity = Gaia XP [M/H] (mh_xgboost), stars with XP only.** Chosen because PREREG3 showed GALAH's survey [Fe/H] is
  diluted for cool giants and XP puts all three surveys on one scale. Survey [Fe/H] results are reported as secondary.
- Per star from the Gaia DR4 Fourier model: fundamentals and their 2f harmonics are identified as in `split_fourier`
  (harmonic = frequency 2.000 ± 0.2% times an earlier fundamental). LSP component = fundamental in the Eq. 10 region with the
  largest G amplitude (A_LSP, P_LSP); pulsation component = largest non-LSP fundamental (A_puls, P_puls).
- Luminosity control: M_Ks dummies on the fixed 0.25 mag grid. OLS with HC1 errors; logit with `t_common.beta`'s fitter.
- Combination: inverse-variance mean over the three surveys; heterogeneity chi-square reported. z = combined / error.
- **Multiple testing: five hypotheses → family-wise alpha 0.05 split equally (Bonferroni) → each test at alpha = 0.01
  two-sided, |z| >= 2.58.** Results with 2.0 <= |z| < 2.58 are called "suggestive", not significant.

## Hypotheses, physical reasoning and decision rules
**H1 Period ratio.** If the LSP period is set by the star's dynamical scale (an orbit a few stellar radii out, or a mode of the
envelope), P_LSP/P_puls should not depend on metallicity. Test: log10(P_LSP/P_puls) ~ bins + [M/H], stars with both
components. Verdict: "ratio depends on metallicity" if |z| >= 2.58; "no dependence" if |z| < 2.58 and the 99% interval lies
inside ±0.05 dex per dex; else "undetermined".

**H5 LSP period.** At fixed M_Ks, metal-poor giants are hotter and smaller, so both a companion orbit near the star and an
envelope mode should have SHORTER periods: slope of log10 P_LSP on [M/H] (has_LSP stars) > 0. Verdict: "supported" if
z >= 2.58; "opposite" if z <= −2.58; else "not detected".

**H2 Light-curve shape.** If metal-poor LSPs are larger because a dusty cloud obscures more of the star, their light curves
should be more eclipse-like (non-sinusoidal), i.e. more often need a 2f harmonic. Test: logit(LSP component has a harmonic in
the Gaia model) ~ bins + [M/H] + log10 A_LSP (amplitude controls detectability), has_LSP stars. Verdict: "supported" if the
[M/H] coefficient z <= −2.58; "opposite" if z >= 2.58; else "not detected". Descriptive: A(2f)/A(f) vs [M/H] where present.

**H3 Infrared excess (dust).** Dust condensation needs metals, so the usual expectation is MORE mid-IR excess at higher
[M/H]; the obscuration picture for larger metal-poor LSPs would instead need more dust at lower [M/H]. Test: among has_LSP
stars in the WISE table with w3sigmpro finite and cc_flags character for W3 == '0': E = K_2MASS − W3 ~ bins + [M/H] + T_eff
(survey T_eff, linear). Two-sided. Verdict: "dust rises with metallicity" if z >= 2.58; "dust rises toward low metallicity"
if z <= −2.58; else "no dependence detected". Secondary (descriptive): log10 A_LSP ~ bins + [M/H] + E — how much the [M/H]
slope changes when E is added.

**H6 Radial-velocity amplitude.** If the LSP is a companion, its RV amplitude measures the companion's mass and orbit, not the
atmosphere; a metallicity effect that lives in the brightness (opacity, dust) should then be absent in RV. Test, has_LSP stars
with a finite Gaia RV amplitude at the LSP component: b_RV = slope of log10 A_RV,LSP on [M/H]; b_G = slope of log10 A_LSP on
[M/H] for the same stars (both with bins). Verdict: "brightness-only dependence" if b_G <= −2.58 sigma AND b_RV − b_G >=
+2.58 sigma (difference error by bootstrap over stars, 300 draws, seed fixed); "RV follows brightness" if b_RV <= −2.58 sigma;
else "undetermined".

## Not done
No other subsets, cuts, colours or metallicity scales; no change of the alpha split after seeing results. Anything else is
labelled exploratory.
