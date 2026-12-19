# Pre-registration, round 5 (written after round 4, before any round-5 computation)

Known from round 4 (results/round4_results.json): within-GC XP bias b = −0.20 ± 0.08 (2.4σ, 265 stars, 60 clusters,
score ≥ 2); APOGEE −0.32 ± 0.17 (1.9σ, 30 stars, not replicated by the ≥ 2σ rule); outside 1 r_h −0.21 ± 0.12 (1.8σ).
If applied to the field with true slope 0, the XP bias predicts 100% of the GALAH slope, 65% of DR19 and 44% of APOGEE.
Data availability checked before writing (counts only): GALAH DR4 has 26 GC sample stars (12 clusters, 5 with ≥ 2 stars);
359 GC stars with score ≥ 1 have XP; the open-cluster LPV table of v4 has 54 stars (each with its own XP [M/H] and the
median XP [M/H] of non-variable members of its cluster). None of the round-5 statistics has been computed.

## H18 (continued): independent tests of the amplitude-dependent metallicity bias
- V20a Open clusters (fully independent stars: younger, near-solar metallicity): delta = mh_own − mh_cl regressed on
  log10 A_puls + M_RP (linear); A_puls from DR4 Fourier models as before; bootstrap by star. REPLICATES if slope < 0 at
  ≥ 2σ; "same sign, weak" if < 0 at 1–2σ; "not replicated" otherwise. Expected low power.
- V20b GALAH DR4 within GC (flag_fe_h = 0), same within-GC model as round 3/4. Descriptive (low power declared).
- V20c XP within GC, score ≥ 1 (enlarged; contains V18a stars). SUPPORTED if b < 0 at ≥ 2σ.
- V20d Meta-analysis across measurement systems within GC: inverse-variance mean of V20c (XP), V18b (APOGEE) and V20b
  (GALAH). This is the pre-registered discovery statistic for H18.
## Discovery rule
Hypothesis-level tests: 17 + 1 = 18 → Bonferroni |z| > 3.26. H18 is a discovery only if V20d z ≤ −3.26 AND V20a
REPLICATES (open clusters, ≥ 2σ, same sign). Otherwise: "suggestive" if V20d z ≤ −2, else "not supported".
