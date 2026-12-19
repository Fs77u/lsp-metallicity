# Pre-registration, round 7 (written after round 6, before any round-7 computation)

Known: round 6 REFUTED the single-bias model by its pre-registered fit criterion (chi2 = 16.1, 1 dof, p = 6e-5), although it
fits far better than a no-bias model (chi2 = 156, 2 dof) and gives δ_field = +0.07 ± 0.03, equal to δ_GC; b_field = −0.42 ±
0.03 is 2.7σ from b_GC = −0.21 ± 0.07. Round 1: the GC amplitude–metallicity slope is +0.61 in M_RP bins but +0.18 in M_Ks
bins. The v4 cluster LSP test (T7, x7) used M_RP bins: β = −0.99 ± 0.34 (A_puls > 0), +1.00 ± 0.45 with log A_puls.
The field analogue (x_field_apuls) uses M_Ks bins: −0.45 ± 0.09 and −0.69 ± 0.09 with log A_puls.
Not computed by anyone: the cluster LSP test in M_Ks bins.

## H22 The "reversal at fixed pulsation amplitude" in clusters is a luminosity-scale artefact
Sample: T7/x7 GC sample (score_lpv ≥ 3, M_RP < −2, A_puls > 0) with finite M_Ks (2MASS). Logit of LSP dominance on
[Fe/H] with M_Ks bins (0.5 mag, min 15, as round 1), cluster bootstrap (1,000; failed fits dropped and counted).
- V22a: no amplitude covariate.  V22b: + log10 A_puls.  V22c: + log10 A_puls + (BP−RP)_0.
- Reference on the same stars: the same three fits in M_RP bins.
Predictions if H22 holds: β(V22b) ≤ 0, or β(V22b) within 2σ of the field value −0.69 ± 0.09, AND β(V22b) is lower than the
M_RP-bin value by ≥ 1σ (combined). Refuted if β(V22b) > 0 at ≥ 2σ.
## Discovery rule
Hypothesis-level tests: 19 + 1 = 20 → Bonferroni |z| > 3.29 (two-sided) for any discovery claim. H22 is a methodological
check on v4 and is not itself a discovery claim.
