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
