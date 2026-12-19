# Pre-registration, round 15 (written after round 14, before any round-15 computation)

Known: round 14: on Gaia DR4 GSP-Spec (RVS; independent of APOGEE), LSP stars are more metal-poor than non-LSP stars at
fixed M_Ks by −0.075 ± 0.013 dex (DR19 −0.080 ± 0.016, GALAH −0.127 ± 0.030, APOGEE −0.014 ± 0.028); the survey-minus-GSP
difference is +0.017 ± 0.009. So the field LSP–metallicity signal is not a bias of the survey pipelines relative to Gaia RVS.
Remaining loophole: a bias common to all spectroscopy of LSP stars (including RVS). v4 tested this within clusters with XP
(+0.02 ± 0.04) and APOGEE (−0.03 ± 0.06), never with GSP-Spec.

## H35 GSP-Spec reads LSP stars low even when the true metallicity is the same (within-cluster test)
GC members (not ellipsoidal, score_lpv ≥ 1, any M_RP, finite M_Ks, colour, mh_gspspec), clusters with ≥ 2 stars:
mh_gspspec ~ cluster fixed effects + M_Ks + (BP−RP)_0 + LSP-dominance indicator; cluster bootstrap (1,000).
- "COMMON BIAS POSSIBLE" if the LSP coefficient ≤ −0.04 and < 0 at ≥ 2σ.
- "NO COMMON BIAS DETECTED" if within 2σ of 0; additionally "EXCLUDES the field effect" if −0.075 lies outside the 95%
  interval (coefficient − 1.96σ > −0.075).
- Secondary (reported only): same with + log10 A_puls (stars with A_puls > 0 or LSP-only), and with good flags only.
Prior: NO COMMON BIAS DETECTED, without excluding the field value (low precision).
## Discovery rule
Tests: 30 + 1 = 31 → |z| > 3.15. Not a discovery claim.
