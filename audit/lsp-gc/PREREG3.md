# Pre-registration, round 3 (written after round 2, before any round-3 computation or XP download)

Known from round 2 (results/round2_results.json): on a common K-band luminosity basis, adding intrinsic colour takes the
GC slope to +0.06 ± 0.08 (consistent with zero) while the field stays at −0.19; Δ = +0.26 ± 0.09. log P reduces Δ to
+0.27 ± 0.05. APOGEE replicates the negative field slope (−0.22 ± 0.03, independent of GALAH/DR19). astroNN age makes the
field slope more negative (age is positively correlated with [Fe/H] in this LPV sample, r = +0.43, which itself is odd).
The GC slope does not come from metal-rich clusters ([Fe/H] ≤ −0.8: +0.35 ± 0.11).
Reading after round 2: at fixed K luminosity and colour, GC giants show no amplitude–metallicity trend; field giants do.
Known before writing H15b: v4 found that XP metallicities of GC LPVs fall with the DOMINANT amplitude within clusters
(−0.23 ± 0.09, non-LSP, [Fe/H] > −1.5). H15b uses A_puls instead and all clusters, but is not blind.

## H15 The field trend is a metallicity measurement bias that grows with pulsation amplitude
If strongly pulsating giants are measured too metal-poor by b dex per dex of log A_puls, a field sample whose true slope is
zero (like the GC after controls) shows a negative slope.
- b_req (per field survey) = residual cov(FE, log A)/residual var(log A), residuals after M_Ks bins and (BP−RP)_0
  (the b that alone produces the observed field slope when the true slope is 0).
- V15a: within-GC APOGEE DR17 [Fe/H] (FE_H_FLAG = 0) of GC sample stars (A_puls > 0): FE_H ~ cluster fixed effects +
  M_Ks (linear) + (BP−RP)_0 + log10 A_puls; cluster bootstrap. Compared with b_req(APOGEE).
- V15b: same with Gaia XP metallicities (Andrae+2023, external.xgboost_table1). Compared with b_req(XP), where b_req(XP)
  is computed from the field (GALAH+DR19 stars, A_puls > 0) using their XP metallicities instead of spectroscopic ones.
- Verdict for each: SUPPORTED if b_GC < 0 at ≥ 2σ and |b_GC| ≥ 0.5 |b_req|; REFUTED if b_GC ≥ 0 or (b_GC − 2σ) >
  0.5 b_req (b_req is negative, so this means the GC bias is less than half the required one at 2σ); otherwise INCONCLUSIVE.
- Prior: V15a INCONCLUSIVE (≈ 40 stars); V15b partial support.

## H17 Luminosity + temperature + period unify both samples
V17: both samples, K bins + (BP−RP)_0 + log P_puls. Prediction if true: Δ within 2σ of 0 AND |δ_F| < 0.1.
Refuted if Δ > 0 at ≥ 3σ or δ_F < −0.1 at ≥ 3σ. Prior: refuted (field slope barely moved with either control alone).

## Discovery rule
Hypothesis-level tests: 14 + 2 = 16 → Bonferroni |z| > 3.23 and independent replication (APOGEE for field claims).
