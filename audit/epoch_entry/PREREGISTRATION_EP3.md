# Pre-registration EP3 (globular clusters, epoch photometry) and D1 (DR19 selection unified)

Written 2026-12-19 ~09:45 UTC, before any epoch light curve of cluster giants was downloaded, before DR4 parallaxes of the
survey samples were retrieved, and before any of the fits below. Requested by the final external review (priorities 2 and 3).

## EP3 — globular-cluster member giants classified from DR4 epoch photometry
- Sample: the member giants of U7 (audit/referee6/u7_gc_denominator.py: VB21 clusters with Harris [Fe/H], membership as in
  the paper, −5 ≤ M_RP < −2, catalogue ellipsoidal candidates removed; 7,517 stars), further restricted to stars outside one
  half-light radius (r > r_h, VB21) and RUWE < 1.4, to limit crowding. Counts reported.
- Light curves: G and RP epochs (datalink, as EP). Classifier: ep2 unchanged (G band; Eq. 10 on the dominant component; scale 1.0).
  "Clean" label: two-band confirmation, alias and P ≥ 1,500 d rules exactly as EP2.
- Model: P(y | giant) with 0.5-mag M_RP bins (−5 to −2) and cluster [Fe/H] (Harris), as U7; uncertainty by cluster bootstrap (2,000).
- Red-noise control: OU simulation as EP2 (τ = 300 d, each star's own std and epochs) → β_sim.
- Rule: main label β with bootstrap 95% interval entirely < 0 → "clusters support the association without catalogue and spectra";
  interval entirely > −0.3 → "clusters do not support it"; otherwise "grey". Same rule reported for the clean label.

## D1 — one selection for all three surveys (DR4 parallaxes)
- Samples: APOGEE (2,723), GALAH (1,399) and DR19 new stars flag-free (3,112) and flag-passing (2,927), as in Table 1.
- Unified cut, identical for all: DR4 parallax/error > 5 and M_Ks = Ks − A_Ks + 5 log10(ϖ_DR4/100) < −4.5, with A_Ks from the
  same source for all three surveys (0.078 × A0 from the project's 3-D map column used for DR19, where available; otherwise the survey value), score_lpv ≥ 3, no ELL.
- Report β per survey, IVW, Cochran Q and the DerSimonian–Laird random-effects mean with Hartung–Knapp 95% interval, for both DR19 versions.
- Parallax-precision split within the same luminosity band: |ΔK| < 0.3 (ΔK = M_Ks − (−6.92 − 0.62[Fe/H])), β for ϖ/σ > 10 vs 5 < ϖ/σ ≤ 10, per survey and combined.
- Rule: if Q of the unified samples falls below the 95% critical value (5.99) and the random-effects interval excludes zero →
  "the heterogeneity was produced by the selection"; if Q stays > 5.99 → "heterogeneity is not produced by the selection"; otherwise descriptive.
