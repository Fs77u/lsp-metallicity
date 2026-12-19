# Bulge amplitude–metallicity: OGLE I (+0.24) vs Gaia DR4 G (−0.22) — resolved (2026-12-19)

Pre-registration: `PREREGISTRATION.md` (commit b426431, written before any cross-matched amplitude was computed).
Scripts: b01 (match) → b02 (DR4 G/BP/RP Fourier models) → b03 (S0–S4) → b00+stage3_bulge/02+b04 (full OGLE check) → b05 (figure).
Results: `results/bulge_band.csv`, `results/full_ogle.csv`, `fig_bulge_band.png`.

## Verdict (pre-registered rule 1): **analysis difference, not band**
The sign flip comes from how luminosity was held fixed, not from the photometric band, blending or TiO.
- The OGLE number (+0.24) was measured in a narrow band of dK = M_K − M_K,TRGB([M/H]) with dK as covariate.
  Because M_K,TRGB = −6.92 − 0.62[M/H], at fixed dK a metal-rich star is 0.62 mag dex⁻¹ brighter, and LSP
  amplitudes grow with luminosity (d log A/dM_K ≈ −0.47 to −0.58). This shifts the slope by ≈ +0.3 dex dex⁻¹.
- The Gaia number (−0.22) and the field result were measured at fixed M_K (the field profile uses dK bins but
  M_K as covariate, scripts/stage3_agb/07_beta_profile.py).

## Numbers
**Same stars, same regression, two bands** (OGLE×DR4 cross-match ≤1″, 4,933 non-ELL stars with XP [M/H] and K;
588 non-Mira stars whose LSP period agrees within 10% in both catalogues):

| control | A_I (OGLE) | A_G (DR4) | A_BP | A_RP |
|---|---|---|---|---|
| fixed M_K | +0.01 ± 0.05 | +0.05 ± 0.04 | +0.13 ± 0.04 | +0.06 ± 0.04 |
| dK (OGLE style, 0≤dK<1.8) | +0.15 ± 0.05 | +0.15 ± 0.04 | +0.22 ± 0.04 | +0.17 ± 0.04 |

I and G agree within 1σ under either control → rule 1.

**Ingredient swap** (matched, non-Mira, OGLE LSP stars; d log A/d[M/H] unless noted):
| step | slope |
|---|---|
| S3a OGLE setup (dK band 0–1, dK covariate, A_I) | +0.146 ± 0.026 |
| S3b → luminosity control M_K | **−0.106 ± 0.023** (sign flips here) |
| S3c → regression direction d[M/H]/d log A | −0.099 ± 0.021 |
| S3d → DR4 LSP definition (still A_I) | −0.030 ± 0.028 |
| S3e → band G = Gaia setup (d[M/H]/d log A) | −0.111 ± 0.029 |
| same with dK control but G band (post hoc) | +0.127 ± 0.023 |

**Full OGLE sample** (original stage3_bulge pipeline on 21 of its 160 random HEALPix pixels, 7,430 stars; the
archive needs ~3 h for all 160):
- LSP, original setup: +0.209 ± 0.032 (reproduces +0.24); same 839 stars at fixed M_K: −0.082 ± 0.041;
  −8<M_K<−5 at fixed M_K: −0.139 ± 0.021 (reverse regression −0.150 ± 0.021).
- Pulsation amplitude: original +0.218 ± 0.025; at fixed M_K −0.129 ± 0.015.
- dK band + M_K covariate (field style): −0.08 to −0.11 for LSP in all three bands of dK.

So at fixed luminosity the bulge shows the **field sign in both I and G** (metal-poor → larger amplitude), with
a smaller size than the field (≈ −0.1 vs ≈ −0.3).

**Band ratio** (588 same-LSP stars): log(A_G/A_I) vs [M/H] = +0.010 ± 0.026 (none). At fixed colour it is
+0.10 ± 0.03 (3.2σ; metal-rich stars have slightly larger G/I at the same BP−RP or V−I), cancelled in the
population by the colour–metallicity correlation. Crowding terms are null (log density −0.06 ± 0.07,
ipd_frac_multi_peak −0.002 ± 0.002). Median A_G/A_I = 0.69, A_RP/A_I = 0.57.

**Incidence on the same stars** (S4, logit per dex, −8<M_K<−5, 4,357 stars): OGLE dominant-period LSP
−0.94 ± 0.14, OGLE any-period −0.18 ± 0.09, DR4 dominant (Eq. 10) −0.32 ± 0.09. Both classifications give
the same sign.

## Consequences for the paper (v3)
1. Sect. 6/Discussion: replace "OGLE I gives +0.24, DR4 G gives −0.22, so the amplitude relation is not
   understood" by: the difference is the luminosity control; at fixed M_K the bulge has the field sign in
   both bands (OGLE I −0.14 ± 0.02, DR4 G −0.08 ± 0.02 in log A on [M/H]); at fixed distance from the
   TRGB the sign is positive in both bands.
2. Appendix C interpretation ("amplitudes behave as expected from metallicity alone … as they also do in the
   nearly coeval bulge, +0.24") loses its bulge support and must be removed or restated with the control.
   Whether the MC amplitude comparison has the same issue should be checked (not done here).
3. Referee point 2 (band/blending): no evidence that the G-band amplitudes, hence the Eq. 10 classification and
   the injection–recovery model, depend on [M/H] through the band at the population level (G/I ratio slope
   0.01 ± 0.03; no crowding dependence). The incidence slope has the same sign with OGLE and DR4 classifications.

## Limits
- Same-LSP subsample (588) is selected on DR4 recovering the OGLE LSP; it is used only to compare bands on
  identical stars, not for the size of the slope.
- XP [M/H] for both; A_K from J−K per pixel (OGLE style) or the 3D map (Gaia style); both give the same result.
- Full-OGLE reproduction uses 21 of 160 pixels (random subset of the original random pixels).
- OGLE and Gaia amplitude definitions differ by a constant factor; only log slopes are compared.
