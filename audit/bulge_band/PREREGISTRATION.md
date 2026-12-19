# Pre-registration: bulge amplitude–metallicity sign flip, OGLE I vs Gaia DR4 G (2026-12-19 02:45 UTC)

Written before any amplitude of the cross-matched sample was looked at. Only the original two numbers
(OGLE I: dlogA_LSP/d[M/H] = +0.24, results/stage3_bulge/bulge_lsp.csv; Gaia G: d[M/H]/dlogA_LSP = −0.22,
paper/checks/referee4_checks.csv) are known.

## Known differences between the two original analyses (listed in advance)
| | OGLE (stage3_bulge/03) | Gaia (referee4_checks) |
|---|---|---|
| sample | OGLE-III bulge OSARG+SRV (Miras removed), XGBoost match in 160 random hp7 pixels | DR4 LPV score≥3 flagged bulge |
| LSP definition | OGLE periods: 150<P<3000 d and P ≥ 5 P_short | DR4 Eq. 10 (P–A boundary) on dominant period |
| amplitude | OGLE catalogue I amplitude of the LSP period | DR4 G Fourier amplitude of the LSP fundamental |
| luminosity control | narrow band 0≤dK<1 with dK = M_K + 6.92 + 0.62[M/H] (contains [M/H]) + A_K | linear in M_K (fixed 8.2 kpc), −8<M_K<−5 |
| regression direction | log A on [M/H] | [M/H] on log A |

Note fixed in advance: at fixed dK a metal-rich star is 0.62 mag/dex brighter in M_K, and amplitudes grow with
luminosity, so the dK control alone can push dlogA/d[M/H] positive.

## Sample
OGLE-III bulge LPVs cross-matched (≤1″) to DR4 LPVs (score≥3, flagged bulge, from stage3_stars.parquet), with
XGBoost [M/H] and 2MASS K; ELL/ECL removed. "Same LSP" subsample: OGLE LSP period (as in stage3_bulge) and DR4
LSP fundamental agree within 10%.

## Steps
- S0 Reproduce both original numbers.
- S1 (primary) On same-LSP stars, one regression for every band: log A_X = a + b[M/H] + c M_K + d A_K
  (−8<M_K<−5), X ∈ {I (OGLE), G, BP, RP (DR4)}. Also with dK band control (OGLE style) for all bands.
- S2 log(A_G/A_I) and log(A_RP/A_I) vs [M/H], then adding (a) colour (BP−RP, and V−I) as temperature proxy,
  (b) crowding: Gaia source density in the hp7 pixel (G<21, anomaly-data/dens_hp7), ipd_frac_multi_peak,
  OGLE I mag, (c) A_K.
- S3 Ingredient swap: starting from the OGLE setup, change one ingredient at a time (sample → matched;
  luminosity control dK band → M_K linear; regression direction; LSP definition OGLE → DR4; band I → G) and
  report the slope after each change.
- S4 (secondary) LSP incidence β on the same matched stars with the OGLE vs the DR4 classification.

## Decision rules (S1/S2)
1. If on same-LSP stars with the same regression the I and G slopes have the same sign (or differ by <3σ):
   verdict **"analysis difference, not band"**; the cause is attributed by S3 to the ingredient(s) whose swap
   flips the sign.
2. If they differ by ≥3σ in opposite signs: look at log(A_G/A_I)–[M/H] slope s.
   - s remains ≥3σ after colour + crowding + A_K controls → **"bandpass (physical)"**.
   - s falls below 2σ with colour alone → **"temperature-driven bandpass (TiO)"**.
   - s falls below 2σ with crowding controls but not colour alone → **"photometric/blending"**.
   - otherwise **grey**.
Implication for the paper is stated either way: whether the DR4 G-band LSP classification / detection-efficiency
model should depend on [M/H] through the band amplitude ratio.
