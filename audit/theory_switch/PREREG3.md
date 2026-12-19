# Pre-registration 3: why do GALAH and DR19 disagree for strong pulsators?

Written 2026-12-19 ~04:30 UTC, after PREREG.md results (GALAH, DR19) and the APOGEE hold-out run were seen, and **before
any quantity below was computed** (XP values for GALAH/DR19 are fetched after this file is frozen). Frozen by commit on
branch `claude/lsp-theory-prereg` (hash/time in `PREREG3_FREEZE.txt`).

## What is already known
gamma = slope of log10 A_LSP on [Fe/H] at fixed M_Ks, has_LSP stars (PREREG.md P1 definition, same code `switch_test.py`).
Strong regime S (A_puls >= 0.03): GALAH −0.003 ± 0.037, DR19 (no flags, 15 duplicates removed) −0.221 ± 0.048,
APOGEE (hold-out) −0.143 ± 0.036. Delta0 = gamma_S(GALAH) − gamma_S(DR19) = +0.218 ± 0.061 (3.6 sigma).
Weak regime W: GALAH −0.082 ± 0.020, DR19 −0.198 ± 0.022, APOGEE −0.182 ± 0.029 (GALAH also shallower).
v4 T5 (already seen): r(XP, GALAH [Fe/H]) = 0.69 vs 0.93 (DR19) and 0.92 (APOGEE); d[Fe/H]/dlog A_LSP among LSP stars
−0.10 (GALAH survey) vs −0.26 (GALAH XP).

## Candidate explanations and their predictions
- **C1 metallicity scale / noise in GALAH (regression dilution).** If GALAH [Fe/H] is noisier or compressed for these cool
  giants, all GALAH slopes are pulled toward zero. Prediction: with Gaia XP [M/H] (mh_xgboost, one scale for every survey) in
  place of the survey value, on the same stars, the GALAH–DR19 difference in gamma_S shrinks. Also reported: the slope of
  GALAH [Fe/H] on XP [M/H] (and the same for DR19, APOGEE), LSP giants with A_puls >= 0.03, OLS.
- **C2 sample composition.** GALAH and DR19 sample different luminosities, temperatures and pulsation amplitudes. Prediction:
  reweighting DR19 S stars (has_LSP) to the GALAH S distribution in cells of M_Ks (0.5 mag bins on the fixed grid -9.0…-4.5),
  log10 A_puls (tertiles of the pooled GALAH+DR19 S has_LSP stars) and Teff (<3500, 3500–3800, >=3800 K, survey's own Teff)
  brings DR19 gamma_S to GALAH's. Weights w = (GALAH share of cell)/(DR19 share of cell); cells without DR19 stars are dropped
  (fraction of GALAH stars lost is reported). Weighted OLS with the same model; robust (HC1, weighted) errors.
- **C3 non-linearity / [Fe/H] range.** DR19 reaches lower [Fe/H]. Prediction: fitting both surveys only in the common range
  −1.0 <= [Fe/H] <= +0.3 (survey values) removes most of the difference.
- **C4 chance.** Prediction: the three gamma_S values (GALAH, DR19, APOGEE) are consistent: chi-square with 2 d.o.f.
  about their inverse-variance mean has p > 0.01.

## Decision rule (same for C1–C3)
Delta = gamma_S(GALAH) − gamma_S(DR19) under the modification, with its error (quadrature of the two fits; for C2 the
reweighted DR19 fit). C1 uses XP on stars with XP in both surveys; the baseline for C1 is recomputed on exactly those stars
with survey [Fe/H] (Delta0_XPstars) and the comparison is to that.
- **EXPLAINS** if |Delta| < 2 sigma AND |Delta| <= 0.5 |baseline Delta|.
- **PARTLY** if |Delta| <= 0.75 |baseline Delta| but the EXPLAINS condition fails.
- **DOES NOT EXPLAIN** otherwise.
C4: "chance plausible" if p > 0.01, "not chance" if p < 0.001, else "unclear".
The W-regime difference under each modification is reported descriptively (no rule).
No other cells, weights, ranges or metallicity sources will be tried; anything further is labelled exploratory.
