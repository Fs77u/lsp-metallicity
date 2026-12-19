# Pre-registration, round 4 (written after round 3, before any round-4 computation)

Known from round 3 (results/round3_results.json): within clusters (true [Fe/H] fixed), measured metallicity falls with
log A_puls at fixed M_Ks and colour: XP −0.19 ± 0.09 (198 stars, 50 clusters; required to explain the whole field trend
−0.34), APOGEE −0.32 ± 0.18 (30 stars; required −0.46). Both INCONCLUSIVE by the round-3 rule. K + colour + log P does not
unify the samples (field −0.18, GC +0.07). The expanded samples below have NOT been examined.

## H18 Field "metal-poor giants pulsate more strongly" is (largely) an amplitude-dependent metallicity measurement bias
Model for all within-GC fits (as round 3): measured [M/H] ~ cluster fixed effects + M_Ks + (BP−RP)_0 + log10 A_puls;
cluster bootstrap (1,000); clusters with ≥ 2 usable stars.
- V18a (XP, expanded): GC members, not ellipsoidal, score_lpv ≥ 2, A_puls > 0, any M_RP, finite M_Ks, colour and XP.
  SUPPORTED if b < 0 at ≥ 2σ. REFUTED if b ≥ 0. This sample contains the 198 round-3 stars (not independent of V15b).
- V18b (APOGEE, expanded, independent instrument and pipeline): same selection with APOGEE DR17 FE_H (FE_H_FLAG = 0).
  REPLICATES if same sign as V18a at ≥ 2σ; otherwise "not replicated".
- V18c (crowding check): V18a without stars inside 1 half-light radius. SUPPORTED-robust if b < 0 at ≥ 2σ.
- V18d (descriptive): field slope predicted from the V18a bias if the true field slope were 0
  (b × residual var(log A)/residual var([Fe/H]), per survey), as a fraction of the observed slope.
## Discovery rule
Hypothesis-level tests: 16 + 1 = 17 → Bonferroni |z| > 3.25. H18 counts as a discovery only if V18a has b < 0 at
≥ 3.25σ AND V18b replicates (≥ 2σ, same sign) AND V18c stays ≥ 2σ.
