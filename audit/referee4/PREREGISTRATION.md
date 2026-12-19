# Pre-registration: Magellanic depth smearing (a) and A2/A1 injection–recovery (b)
Second external referee report of 2026-12-19, point 5 (second bullet). Written 2026-12-19 before any number below was
computed. At the time of writing: the Gaia DR4 Magellanic LPV table (`data/mc_lpv.parquet`) is being re-downloaded and has
not been opened; the OGLE-III light curves of the stage-6 harmonic sample (5,585 stars, `results/stage6_harmonic/mc_stars_all.csv`)
are re-downloaded but no injection has been run. Already known (published): OR = 0.713 ± 0.127 in ln (n_SMC = 334,
n_LMC = 5,072) for M_RP −3.8..−2.5, `lsp_dom`, model `smc + (M_RP+3) + (log n_obs − 2.8) + is_C`
(`scripts/stage2_metal/07_mc_compare.py`); the paper's A2/A1 numbers 0.386 / 0.291 (S/N-, M_I- and log P-quartile-weighted
median of raw A2/A1 over all stars, P21 sample with catalogue amplitude ≥ 0.04 mag) and harmonic detection 0.90 / 0.80
(A2/σ_A2 ≥ 4); and stage 6 (PR #32), where a complete sample selected on fitted A1 gave SMC − LMC = +0.019 ± 0.013.

## (a) Can the SMC's line-of-sight depth (plus its greater distance) turn the LMC into OR ≈ 0.71 just below the tip?
Sample, LSP flag, band and logistic model exactly as in `07_mc_compare.py` (`all` cut).
Pseudo-SMC from the LMC alone, 200 realisations per setting:
1. Randomly split the LMC stars into two halves A and B.
2. Half A ("pseudo-SMC"): M_RP' = M_RP + N(0, σ), σ ∈ {0, 0.2, 0.3, 0.4, 0.5} mag. Band membership and the M_RP covariate use M_RP'.
3. Variant D1 (depth only): as 2.
   Variant D2 (depth + distance/detection): in addition, the star is moved 0.50 mag fainter (SMC − LMC distance modulus) plus the
   smear Δ = 0.50 + N(0, σ). Each published G amplitude is degraded as photon noise would: the detection floor at the original G,
   floor(G) = 5th percentile of the published amplitudes of all LMC periods in bins of 0.25 mag in G, is compared with
   A·10^(−0.2Δ); periods with A·10^(−0.2Δ) < floor(G) are deleted (amplitudes of surviving periods are kept at their published
   values, so Eq. 10 is applied to unchanged amplitudes); stars that lose every period leave the catalogue; `lsp_dom` is recomputed
   with `lspml.criteria.lsp_flags`. Stars with G + Δ fainter than the 99.5th percentile of G of the real SMC sample leave the catalogue.
   n_obs is kept.
4. Fit the same logistic model to half A (flag 1) vs half B (flag 0); record OR_sim.
Report the mean ln OR_sim over realisations and its realisation spread, per σ and variant. Also, descriptive: the observed SMC vs
LMC OR after applying to the real SMC nothing and to the whole LMC the same D2 degradation (σ = 0.3), i.e. the "corrected" OR.
Rule (on D2, the realistic variant; D1 reported alongside):
* "reproduced" if for some σ in 0.2–0.5 the mean OR_sim ≤ 0.86 and |ln 0.713 − mean ln OR_sim| < 0.127;
* "not reproduced" if mean OR_sim ≥ 0.90 for every σ in 0.2–0.5;
* otherwise "partly".
Sanity check: σ = 0, D1 must give mean OR_sim within 0.03 of 1.

## (b) Is A2/A1 SMC > LMC a Ricean/selection bias? Injection including stars with no harmonic
Universe: the 5,585 stars of `mc_stars_all.csv` (catalogue LSP amplitude ≥ 0.02 mag; LMC sub-sampled). LMC stars are weighted by
the inverse of their sampling fraction within their catalogue-amplitude group (≥ 0.04 / 0.02–0.04) so that the amplitude mix
matches the full catalogue; SMC stars have weight 1.
Per star, the base fit of `scripts/stage6_harmonic/01_mc_robust.py` (quadratic trend + short period + LSP fundamental and first
harmonic, in flux) gives the nuisance model, residuals, A1, σ_A1 and phase. Injected light curve on the real epochs:
nuisance + A1_true [cos(ωt+φ) + R_true cos(2ωt + 2φ + Δφ)] + residuals rolled by a random shift (25–75% of the length).
A1_true = sqrt(max(A1² − σ_A1², (0.5 σ_A1)²)). Δφ drawn from the observed harmonic phases of LMC stars with A2/σ_A2 ≥ 4.
Null scenarios (identical R_true distribution in both galaxies, independent of galaxy and amplitude):
* N1: R_true = 0.30 for every star.
* N2 (main null): 20% of stars R_true = 0 (no harmonic); 80% draw R_true from the debiased Rd of LMC stars with S/N(A1) ≥ 20.
* N3 (descriptive, not a null of "no metallicity effect"): R_true follows the LMC relation of Rd on log A1 (linear fit in LMC stars
  with S/N ≥ 10, plus the residual scatter), the same relation in both galaxies.
Pipeline applied to each injected realisation exactly as for the paper's numbers:
1. Selection: injected catalogue amplitude A_cat,inj = A_cat × ptp_inj / ptp_obs, where ptp is the peak-to-peak (in mag) of the
   fitted fundamental + harmonic model; keep A_cat,inj ≥ 0.04 mag.
2. Weights: SMC-quartile bins of M_I, log P and log S/N (S/N = A1/σ_A1 of the fit), as in `09_p23_harmonic.py`.
3. Statistics: weighted median of raw R = A2/A1 per galaxy and SMC − LMC difference D; weighted harmonic-detection fraction
   (A2/σ_A2 ≥ 4) and its difference H.
K = 20 realisations per scenario. The same pipeline on the real light curves gives D_obs and H_obs (bootstrap SE from 300 resamples).
Also reported: D under the stage-6 complete selection (fitted A1 ≥ 0.012, no catalogue cut) for each null.
Rule (N2 is the main null; σ = sqrt(SE_obs² + SE_sim²), SE_sim = realisation spread / sqrt(K)):
* "artefact" if D_obs − D_N2 < 2σ;
* "survives" if D_obs − D_N2 ≥ 3σ and D_N2 < 0.5 D_obs, and the same holds for N1;
* otherwise "grey".
The same rule is applied separately to H (harmonic detection fraction).
