# Pre-registration: checks requested by the external referee report of 2026-12-19 (verdict "reject")

Written before any of the numbers below was computed. Samples are those of `audit/followup5` (APOGEE DR17 2,724; GALAH DR4 1,399;
SDSS-V DR19 new stars without quality flags 3,112) and the globular-cluster member table `results/stage2_massloss/gc_lpv_members.csv`.
"Combined" = inverse-variance mean of the three surveys.

## R1. Luminosity definition (referee point 7)
Refit β with luminosity bins defined by
(a) M_Ks (current); (b) ΔK = M_Ks − (−6.92 + s[Fe/H]) with s ∈ {−0.4, −0.5, −0.62, −0.7, −0.8} (the published relation has s=−0.62);
(c) M_bol = M_Ks + BC_K, BC_K = 0.72 + 2.65(J−K) − 0.67(J−K)^2 (Bessell & Wood 1984), dereddened J−K;
(d) a natural cubic spline in M_Ks (5 knots) instead of bins;
(e) APOGEE only: ΔK computed with the XP metallicity instead of APOGEE, so that the bin variable and the covariate do not share
measurement errors.
Rule: if the combined β stays < 0 at ≥ 2σ in every variant (a)–(d) and (e) is < 0 at ≥ 2σ → "luminosity definition does not create
the effect". If any variant gives a combined |β| < 1σ → "luminosity-definition sensitive". Otherwise "grey".

## R2. Berkson-type bias of amplitude cuts (referee point 4)
Null simulation per survey (500 replicates): keep each star's [Fe/H], M_Ks bin and LSP fraction per bin, draw LSP status independent
of [Fe/H]; draw log A_dom for LSP stars from a regression of the observed log A_LSP on [Fe/H] + bins with resampled residuals, and for
non-LSP stars from the same regression on the observed non-LSP stars. Apply the cuts A_dom < 0.02, 0.03, 0.05 mag to both groups and
fit β. Rule (per cut, combined over surveys): if the observed β is below the 2.5th percentile of the null distribution for all three
cuts → "amplitude cuts do not create the effect"; if the null mean is ≥ 50% of the observed β for any cut → "cuts can create a large
part of it". Descriptive: β in narrow A_dom bins [0.005,0.01], [0.01,0.02], [0.02,0.03], [0.03,0.05], [0.05,0.1] with the same null.

## R3. Globular clusters (referee point 6)
(a) Composition by class (score_lpv = 1 without period, 1 with period, 2, 3, 4) versus cluster [Fe/H]: share of members and LSP rate.
(b) β for score_lpv ≥ 2 and ≥ 3, luminosity as in the paper (M_RP < −2, 0.5-mag bins) and, where 2MASS K_s is available,
in ΔK bins (A_K = 0.31 E(B−V)).
(c) Leave-one-cluster-out range; excluding ω Cen, M54, NGC 6388, NGC 6441, Terzan 5.
(d) Crowding: excluding stars within 2 r_h (Harris 2010 half-light radius), where r_h can be retrieved.
Rule: the cluster result "survives" if β < 0 at ≥ 2σ (cluster bootstrap) in (b) with score ≥ 3, in (c) without the five clusters, and
in (d); otherwise "fragile". (a) is descriptive and should identify which class reverses the sign when score_lpv = 1 is added.

## R4. Parallax cuts (referee point 8)
APOGEE: for stars with ϖ/σ > 10, add Gaussian parallax noise so that their ϖ/σ distribution matches that of the 5–10 stars,
recompute M_Ks and β (200 replicates). Rule: if the simulated mean β moves from the ϖ/σ > 10 value at least 70% of the way to the
ϖ/σ > 5 value → "dilution explains the steepening"; if < 30% → "selection, not dilution"; otherwise grey.
Also: β within d < 2 kpc for each parallax cut (descriptive).

## R5. Metallicity errors (referee point 8, SIMEX)
SIMEX on APOGEE with assumed per-star errors of 0.05 and 0.10 dex (λ = 0.5, 1, 1.5, 2; quadratic extrapolation); descriptive.

## R6. Spurious Gaia periods (referee point 5), exploratory
Exclude stars whose dominant period lies within 3% of 365, 182.6, 121.7 d or of 62.97 d multiples (Gaia precession) up to 400 d.
Descriptive.
