# Results: pulsation-regime switch (PREREG.md) and age proxy (PREREG2.md)

Freeze: PREREG.md commit bcc21b3 (pushed 2026-12-19 04:03:03 UTC); PREREG2.md commit 8b8ac7f (04:05:21 UTC).
(The "written at" times inside the two files were estimates; the freeze records are authoritative.)
Data: GALAH DR4 1,399; DR19 new stars without flags 3,097 (15 GALAH duplicates removed); DR19 flags variant 2,915.
Sanity: y (dominant period is an LSP) equals [A_LSP > A_puls] for 100% of stars in all three samples; baseline dominance
slopes reproduce v4 exactly (GALAH −0.27 ± 0.10, DR19 −0.53 ± 0.11, DR19 flags −0.78 ± 0.13).
Code: `code/switch_test.py`, `code/age_test.py`; outputs `results/results_main.json`, `results/results_age.json`.
Exploratory (not pre-registered): `code/explore_decomp.py`, `code/explore_masking.py` → `results/explore_*.json`.
Note: `t_common.beta` reports `converged: false` on most fits (also in v4); the coefficients are unchanged from v4, the flag
comes from a strict step tolerance with sparse M_Ks bins.

## PREREG.md — verdict P1: **MASKING EXPLAINS IT** (the switch is not in the LSP amplitude)
slope of log10 A_LSP on [Fe/H], at fixed M_Ks (dex per dex):

| | weak pulsators W (0<A_puls<0.03) | strong S (≥0.03) | S predicted by masking alone (S1) | LSP-only L0 |
|---|---|---|---|---|
| GALAH | −0.082 ± 0.020 (403) | −0.003 ± 0.037 (207) | −0.062 ± 0.036 | −0.057 ± 0.030 |
| DR19 no flags | −0.198 ± 0.022 (865) | −0.221 ± 0.048 (484) | −0.185 ± 0.053 | −0.236 ± 0.033 |
| combined | −0.135 ± 0.015 (−9.0σ) | −0.086 ± 0.029 (−2.9σ) | | |

S − W = +0.049 ± 0.033 (1.5σ); S observed − simulated = +0.026 ± 0.042 (0.6σ). Rule: gamma_W < 0 at ≥3σ and
|S − sim| < 2σ → MASKING EXPLAINS IT.
Threshold-free interaction kappa (FE × log A_puls) = +0.164 ± 0.041 (4.0σ) — but see exploratory (a): masking alone gives
+0.055 ± 0.062 (GALAH) and +0.111 ± 0.075 (DR19), so kappa is mostly masking too.
Truncated-regression (selection-corrected) slopes: W −0.267 ± 0.041, S −0.142 ± 0.044 (S still negative at 3.2σ), S − W 2.1σ.
**P4:** common-support S − W = +2.1σ; DR19 flags alone −1.1σ (opposite); GALAH + DR19 flags 1.5σ → "robust" = false (moot).
GALAH and DR19 disagree: GALAH alone looks like a switch (S ≈ 0, 1.2σ above masking), DR19 shows none.

**P2 (artefact D):** slope of log10 A_puls on [Fe/H] (A_puls > 0): −0.178 ± 0.015 (−11.5σ) → artefact D "ruled out as main
cause" (pre-registered rule: delta < 1σ or negative). Field metal-POOR giants pulsate MORE strongly at fixed M_Ks — the opposite
of what D needs, and the opposite of the globular-cluster result from the v4 thread.
By regime: GALAH W −0.009 ± 0.012, S −0.035 ± 0.022; DR19 W −0.088 ± 0.014, S −0.258 ± 0.033.

**P3 (incidence, descriptive):** logit has_LSP on [Fe/H]: W −0.75 ± 0.12, S +0.41 ± 0.14, S − W +6.4σ. Exploratory (b):
adding log A_puls (which sets the detection threshold) takes DR19 S from +0.50 ± 0.22 to +0.05 ± 0.23; GALAH S stays
+0.28 ± 0.18. So the incidence reversal is also largely masking.

## Exploratory decomposition (not pre-registered)
Dominance means A_LSP > A_puls, so its metallicity slope follows (gamma − delta):

| | gamma − delta (bootstrap) | dominance beta, same stars |
|---|---|---|
| GALAH W | −0.073 ± 0.018 | −0.74 ± 0.16 |
| GALAH S | +0.032 ± 0.038 | +0.27 ± 0.19 |
| DR19 W | −0.110 ± 0.020 | −1.36 ± 0.18 |
| DR19 S | +0.037 ± 0.051 | +0.15 ± 0.23 |

The sign of (gamma − delta) matches the dominance slope in all four cells. Reading: the v4 "switch" in dominance happens because,
in strong pulsators, the ordinary pulsation amplitude grows toward low [Fe/H] about as fast as the LSP amplitude does, so the
LSP does not win more often. The LSP amplitude itself keeps its metallicity dependence in both regimes (after masking).
Caveat: delta inside S is measured on a range-restricted A_puls (≥ 0.03), which biases it.

## PREREG2.md — verdict Q1: **INCONCLUSIVE** (no support for an age/mass explanation)
theta ([O/Fe] coefficient in the dominance logit) = +0.43 ± 0.28 (1.5σ, right sign but weak); |beta_FE| changes by −2%
(−0.417 → −0.425). GALAH alone: beta_FE −0.26 → −0.08 with [O/Fe] (but r(FE, OFE) = −0.79, strongly collinear); DR19 alone:
−0.64 → −0.62 (r = −0.14). Q2 [O/Fe] on log A_LSP: −0.115 ± 0.052; Q3 on log A_puls: −0.182 ± 0.055 — both the OPPOSITE sign
of H-age. Not supportive.

## What this means for the paper
1. The metallicity dependence lives in the LSP amplitude itself and is present in weak, strong and LSP-only giants; it is not a
   "who wins the amplitude contest" artefact (P2 goes the other way). This answers part of the referee's selection worry.
2. The "switch-off in strong pulsators" is not a new physical regime: it is masking plus the pulsation amplitude's own
   metallicity dependence. H-switch as a physical claim is not supported.
3. Open and possibly important: field metal-poor giants pulsate more strongly (both surveys, >10σ combined), while in globular
   clusters metal-rich giants do. An age/mass proxy ([O/Fe]) does not explain it. Gaia G-band amplitude depends on TiO
   absorption and temperature, so a band effect must be excluded before any physical claim.
4. Not modelled: Gaia LPV catalogue entry (an amplitude-dependent selection). It can shape all amplitude–[Fe/H] slopes here.

## APOGEE hold-out (PREREG.md §4, same script) — run 2026-12-19 ~04:22 UTC
Input: rebuilt from the 天文 library table `stage4_apogee/stage4_apogee_stars.parquet` (REPRODUCIBILITY.md route 2',
APOGEE DR17 × Gaia DR4 LPV score>=3, 9,240 rows) + Gaia DR4 Fourier arrays re-fetched by source_id
(`code/build_apogee.py` → `inputs/apogee_build.parquet`). Deviation from PREREG.md: the registered input was the audit's
`build_fresh.parquet` (33 MB, not transferable to this session; data.sdss.org resets every connection here). Route 2' gives
the paper's sample exactly: 2,723 stars, 1,291 LSP-dominant, beta = −0.359 ± 0.115 (paper −0.36 ± 0.12, 2,723); y matches
the dominance recomputed from the arrays for 100%. The A_puls-regime quantities had not been computed for APOGEE before.

| APOGEE | value |
|---|---|
| gamma_W (617 has_LSP) | −0.182 ± 0.029 (−6.2σ) |
| gamma_S (546) | −0.143 ± 0.036 (−3.9σ) |
| gamma_L0 (585) | −0.114 ± 0.037 |
| S − W | +0.039 ± 0.047 (0.8σ) |
| S observed − masking simulation | +0.024 ± 0.039 (0.6σ) |
| selection-corrected (truncated) W / S | −0.191 ± 0.012 / −0.231 ± 0.062 (S − W −0.6σ) |
| P2 delta (log A_puls on [Fe/H], A_puls>0) | −0.213 ± 0.025 (−8.5σ) |
| P3 incidence W / S | −1.09 ± 0.20 / +0.53 ± 0.20 |
Verdict (same rules): **MASKING EXPLAINS IT**; P2 "ruled out as main cause". Hold-out confirmation rule (S − W > 0 at ≥2σ
with W < 0 at ≥2σ): **not met** → the hold-out does not confirm a physical switch; it confirms the GALAH+DR19 verdict.
(The P4 block printed for the APOGEE run is meaningless — the GALAH/DR19 variants do not exist there.)

## PREREG3.md — GALAH vs DR19 discrepancy (frozen d22b9e4, 04:23:30 UTC)
Baseline Delta0 = gamma_S(GALAH) − gamma_S(DR19) = +0.218 ± 0.060 (3.6σ); W regime +0.116 ± 0.030 (3.9σ).
- **C1 (metallicity scale/noise): EXPLAINS.** Same stars (with XP): survey [Fe/H] Delta = +0.219 ± 0.063 (3.5σ);
  with Gaia XP [M/H] Delta = +0.102 ± 0.081 (1.3σ), 47% of baseline. W regime with XP: +0.024 ± 0.033 (0.7σ).
- C2 (composition reweighting, n_eff 217, 11% of GALAH S stars in cells without DR19): Delta +0.181 ± 0.076 (2.4σ) —
  DOES NOT EXPLAIN.
- C3 (common range −1.0…+0.3): Delta +0.530 ± 0.103 — DOES NOT EXPLAIN (gets worse).
- C4 (chance): three-survey chi2 = 14.5, p = 0.0007 — "not chance".
Descriptive: GALAH [Fe/H] − XP robust scatter 0.34 dex overall (DR19 0.11), 0.94 dex for Teff < 3500 K, 0.39 dex at
3500–3800 K, 0.20 dex above 3800 K, while GALAH's quoted e_fe_h is 0.05–0.06. The spread of GALAH [Fe/H] among S LSP stars is
0.60 dex vs 0.27 (DR19). This is classical regression dilution.

### Exploratory (not pre-registered): all three surveys on the XP scale (same stars as above)
gamma_S: GALAH −0.146 ± 0.069, DR19 −0.248 ± 0.042, APOGEE −0.128 ± 0.041 → mean −0.180 ± 0.027, chi2 4.5 (p = 0.11).
gamma_W: −0.158 ± 0.024, −0.183 ± 0.023, −0.193 ± 0.031 → mean −0.176 ± 0.015, chi2 0.9 (p = 0.63).
On one common metallicity scale the three surveys agree, and W and S are the same (S − W = −0.004 ± 0.031): no switch.
(On survey scales: S chi2 12.8, p = 0.002; W chi2 19.0, p = 8e-5.)

### Consequences for v4 (suggestions, not applied)
1. GALAH survey [Fe/H] is too noisy for these cool giants (worst below 3500 K) → GALAH's survey-scale slopes are diluted.
   This is a likely reason for GALAH's weaker dominance beta (−0.27 vs XP on the same stars −0.54, v4 T5) and for the
   GALAH T_eff <= 3500 K value +0.13 ± 0.31 in v4 T1.
2. The LSP-amplitude metallicity slope is about −0.18 dex per dex in every pulsation regime and every survey once one
   metallicity scale is used.
