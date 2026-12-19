# Referee round 5 (third external report on v3): results

Pre-registration: `PREREGISTRATION.md`, commit 358951d (pushed before any number below was computed).
Scripts: `t_common.py`, `t_galah_dr19.py` (GALAH, DR19), `t_apogee.py` (APOGEE; see status). Results: `results/*.json`.
Inputs: GALAH DR4 sample `h03_sample.parquet`, DR19 new stars without flags `dr19_new_noflag_with_aspcap.parquet` and its DR4
LPV cache `lpv_cache_v10.parquet` (copied from the 天文 channel library, built by `followup3`/`followup4`); GALAH DR4 LPV rows
re-fetched with `followup3/h02_lpv_lookup.py`; XP metallicities re-fetched from the Gaia archive (`external.xgboost_table1`).

**APOGEE sample (deviation from the pre-registration):** from ~03:30 UTC every connection from this session to data.sdss.org was reset, so the audit's fresh build (2,724 stars) could not be rebuilt. The APOGEE refits use instead the project's APOGEE×DR4 table `stage4_apogee_stars.parquet` (天文 channel library) with DR4 Fourier models and score_lpv re-fetched from the Gaia archive (`make_apogee_from_project.py`): 2,723 stars, β = −0.3592 ± 0.1145, identical to the paper. `t_apogee.py` also runs on `build_fresh.parquet`.

## T1. Cool-star cut (rule: combined beta for Teff>3500 K negative at >=3 sigma -> "robust")

| sample | all | Teff>3500 | Teff>3700 | Teff<=3500 |
|---|---|---|---|---|
| GALAH DR4 | −0.27 ± 0.10 (1,399) | −0.32 ± 0.11 (1,267) | −0.44 ± 0.16 (666) | +0.13 ± 0.31 (132) |
| DR19 new, no flags | −0.55 ± 0.11 (3,112) | −0.73 ± 0.13 (1,997) | −0.73 ± 0.20 (524) | −0.20 ± 0.22 (1,115) |
| DR19 new, flags (2,927 reconstructed) | −0.80 ± 0.13 | −1.08 ± 0.17 (1,875) | −1.29 ± 0.27 (449) | −0.50 ± 0.25 (1,052) |
| APOGEE DR17 (2,723) | −0.36 ± 0.11 | −0.47 ± 0.13 (2,428) | −0.53 ± 0.16 (1,546) | +0.87 ± 0.42 (295) |
| combined (APOGEE, GALAH, DR19 no flags) | −0.39 ± 0.06 | **−0.49 ± 0.07** (6.9σ) | −0.55 ± 0.10 | |
| GALAH + DR19 no flags | −0.41 ± 0.07 | −0.49 ± 0.08 | | |

Verdict: **robust** (combined Teff > 3500 K negative at 6.9σ).

## T2. Non-cumulative pulsation-amplitude bins (descriptive)
A_puls = largest G semi-amplitude of a published non-LSP fundamental period. Stars with A_puls = 0 (21% of each sample) are LSP
stars by definition (LSP fraction 1.0) and do not constrain beta.

| A_puls bin | GALAH n / f_LSP / beta | DR19 no flags n / f_LSP / beta | DR19 flags |
|---|---|---|---|
| (0, 0.01) | 56 / 0.77 / −1.45 ± 1.00 | 263 / 0.48 / −0.99 ± 0.43 | −0.96 ± 0.44 |
| [0.01, 0.02) | 441 / 0.34 / −0.86 ± 0.22 | 838 / 0.28 / −1.58 ± 0.27 | −1.54 ± 0.29 |
| [0.02, 0.03) | 197 / 0.36 / −0.43 ± 0.31 | 494 / 0.32 / −1.93 ± 0.37 | −2.12 ± 0.42 |
| ≥ 0.03 | 409 / 0.31 / +0.27 ± 0.19 | 861 / 0.33 / +0.14 ± 0.23 | −0.47 ± 0.31 |
| ≥ 0.03, + log A_puls | +0.18 ± 0.20 | −0.55 ± 0.25 | −1.09 ± 0.33 |
| APOGEE (2,723): A_puls=0 585 stars (all LSP); (0,0.01) 156 / 0.51 / −0.96 ± 0.62; [0.01,0.02) 615 / 0.29 / −1.23 ± 0.32; [0.02,0.03) 405 / 0.32 / −1.42 ± 0.34; ≥0.03 962 / 0.33 / +0.44 ± 0.21 (+log A_puls −0.07 ± 0.23) | | |
| combined [0.01,0.02) −1.17 ± 0.15; [0.02,0.03) −1.17 ± 0.20 (chi2 10.5); ≥0.03 +0.29 ± 0.12; ≥0.03 + log A_puls −0.09 ± 0.13 | | |

Within a bin of fixed A_puls, an LSP is dominant when its amplitude exceeds the pulsation amplitude, so these slopes mix incidence
with the larger LSP amplitudes of metal-poor giants.

Related (already computed by the pre-registered null simulation of `audit/referee3` R2, not reported in v3): non-cumulative bins of
the *dominant* amplitude, combined over three surveys, observed vs null mean: [0.005,0.01) +0.50 ± 0.43 vs −1.19; [0.01,0.02)
−0.61 ± 0.12 vs −0.38; [0.02,0.03) −0.87 ± 0.16 vs +0.08; [0.03,0.05) −0.63 ± 0.15 vs +0.25; [0.05,0.1) +0.29 ± 0.16 vs +0.52.

## T3. Stars without XP metallicity
GALAH: 92 stars without XP give beta = −0.88 ± 0.43; DR19 no flags: 150 give −0.67 ± 0.47 (DR19 flags: 135, −1.32 ± 0.68).
Unlike the 183 APOGEE stars (+0.91 ± 0.46), the stars without XP in the two other surveys do not show a positive slope, which
supports a statistical fluctuation for the APOGEE subset.
APOGEE (original pipeline, 2,557 with XP / 166 without; beta without XP +1.03 ± 0.47 with the audit code): KS tests, with/without medians —
G 12.55/12.47 (p 0.55), BP−RP 2.93/2.95 (0.23), RUWE 1.025/1.040 (0.009), |b| 8.6/10.1 (0.019), a_dom 0.029/0.038 (0.019),
G epochs 658/569 (p < 1e−4, the only one below the Bonferroni threshold 0.005), [Fe/H] (0.42), Teff 3729/3695 (0.008), M_Ks (0.32).
BP/RP excess factor: fetch failed (query error), untested. Identifier changes: 0 by construction in the project table (T3a untestable here).
Top 1% |DFBETA|: 27 stars, 5 without XP; LSP fraction 0.26, median [Fe/H] −1.75, Teff 4,181 K; beta without them −0.51 ± 0.12; without
them and without the no-XP stars −0.61 ± 0.13.

## T4. Duplicates
APOGEE–GALAH 49 (from the GALAH replication), GALAH–DR19 (no flags) 15 (12 with flags), APOGEE–DR19 new 0 by construction.
Rule: keep each star in the survey with the smallest beta uncertainty (GALAH). DR19 no flags without the 15: −0.53 ± 0.11 (3,097).
APOGEE main sample–GALAH overlap: 43 stars (the GALAH replication counted 49 against all APOGEE stars). APOGEE without them: −0.32 ± 0.12 (2,680). Combination (APOGEE −43, GALAH, DR19 −15): **−0.377 ± 0.062** (chi2 = 3.5), N = 7,176.

## Eq. 10 + Teff on stars with >= 2 periods (APOGEE, 1,842 stars)
Eq. 10: −0.37 ± 0.14 → + Teff −0.14 ± 0.20 (the period-ratio definition on the same kind of sample goes −0.39 → −0.72, v3).

## T5. Cross-calibration with XP
| | GALAH | DR19 no flags | DR19 flags | APOGEE (v3) |
|---|---|---|---|---|
| N with XP (missing) | 1,307 (92) | 2,962 (150) | 2,792 (135) | 2,541 (183) |
| r(XP, survey) | 0.69 | 0.93 | 0.92 | 0.92 |
| XP − survey, LSP minus non-LSP at fixed M_Ks | −0.029 ± 0.022 | −0.015 ± 0.005 | −0.012 ± 0.005 | −0.020 ± 0.005 |
| d[Fe/H]/dlog A_LSP (survey), LSP stars | −0.10 ± 0.07 | −0.30 ± 0.03 | −0.29 ± 0.02 | −0.156 ± 0.023 |
| d[M/H]_XP/dlog A_LSP | −0.26 ± 0.05 | −0.27 ± 0.02 | −0.26 ± 0.02 | −0.149 ± 0.003 |
| beta survey / beta XP, same stars | −0.23 ± 0.11 / −0.54 ± 0.14 | −0.55 ± 0.11 / −0.72 ± 0.11 | −0.78 ± 0.13 / −0.93 ± 0.13 | −0.47 / −0.64 |

No survey's LSP offset differs from APOGEE's by more than 2 sigma (pre-registered flag not raised).

## T6. DR19 flags
(b) Dropping the flags adds 185 stars (78 LSP; 176 flag_bad, 14 fe_h_flags). Median [Fe/H] of the added stars −0.95 (LSP) /
−1.01 (non-LSP) against −0.58 / −0.52 for the rest; median Teff 3,605 vs 3,555 K; LSP fraction 0.42 vs 0.47; beta of the added
stars alone −0.16 ± 0.27. P(flagged) ~ M_Ks bins + [Fe/H] + LSP + [Fe/H]×LSP: [Fe/H] −3.95 ± 0.33, LSP +0.60 ± 0.41,
interaction +1.33 ± 0.41. The flagged stars are far more metal-poor and have high leverage; their inclusion flattens beta.
(a) pending (needs the full DR19 ASPCAP table and the DR17 build).

## T7. Globular clusters with a pulsation-amplitude control (addendum, commit abcce9a)
394 cluster LPVs (score>=3, M_RP<−2), all with DR4 Fourier models; 28% have no pulsation period (A_puls = 0; all of them LSP stars).
- reference: −1.04 ± 0.24 (cluster bootstrap)
- (a) pre-registered, + log A_puls + [A_puls=0]: +1.05 ± 0.50, 142/500 bootstrap fits failed (quasi-separation: the indicator predicts
  LSP perfectly). Formal verdict by the rule: "grey". The model is ill-posed; see the exploratory variants below.
- (b) A_puls<0.02: −1.84 ± 1.04 (45 stars, 30 clusters); A_puls>=0.02: −0.18 ± 0.40 (239, 82)
- (c) d log A_puls/d[Fe/H] = +0.61 ± 0.07
- exploratory (`x7_gc_posthoc.py`): A_puls>0, no covariate −0.99 ± 0.34; **A_puls>0, + log A_puls: +1.00 ± 0.45**; all stars with
  log A_puls (A_puls=0 set to 0.003, no indicator): +1.14 ± 0.49. Share of A_puls=0 stars: 0.32, 0.32, 0.23 for [Fe/H] < −1.5, −1.5..−1, > −1.
Reading: at fixed pulsation amplitude the cluster slope is not negative; the cluster "confirmation" is accounted for by the larger
pulsation amplitudes of metal-rich cluster giants.

## Exploratory additions (not pre-registered)
- `x_field_apuls.py` (field analogue of T7, stars with A_puls>0): GALAH −0.26 ± 0.12 → + log A_puls −0.38 ± 0.12; DR19 no flags −0.67 ± 0.13 → −1.09 ± 0.14; combined −0.45 ± 0.09 → −0.69 ± 0.09. d log A_puls/d[Fe/H] = −0.07 (GALAH), −0.36 (DR19), against +0.61 in the clusters.
- `x_galah_entry.py`: catalogue-entry slope in GALAH, P(bright cool giant is a DR4 LPV, score>=3) ~ M_Ks bins + [Fe/H]: −0.69 ± 0.06 (10,487 giants; any score −0.70 ± 0.05; Teff>3500 −0.70 ± 0.06). The APOGEE value was −0.94 ± 0.08.
- `x_score.py`: GALAH score 3 −0.35 ± 0.13, score 4 −0.16 ± 0.16; DR19 no flags score 3 −0.55 ± 0.13, score 4 −0.41 ± 0.19.
- `x_ratio_teff.py` (stars with >= 2 periods): GALAH Eq.10 −0.23 ± 0.12 → +Teff −0.14 ± 0.14, period ratio −0.16 ± 0.13 → −0.08 ± 0.15; DR19 no flags Eq.10 −0.51 ± 0.13 → −0.54 ± 0.17, ratio −0.62 ± 0.14 → −1.11 ± 0.19.

## Addendum 2 (after the external re-review of v4; pre-registered in commit 2c163c3)

### T8. Wide-binary companions — verdict: not testable
37 pairs. GALAH DR4 mainstartable: 0 companions (4 primaries). Gaia DR4 GSP-Spec: 5 values, 0 strict; DR3 GSP-Spec: 1 value, 0 strict.
So 0 usable spectroscopic companion metallicities (rule needs >= 15). Exploratory DR3 GSP-Phot for 11 companions: Spearman rho with the
primary metallicity −0.08 (p = 0.81); medians LSP −0.96 vs non-LSP −0.86 (MWU p = 0.93); values down to −3.3, not usable.
Not searched: APOGEE/SDSS-V (data.sdss.org unreachable), LAMOST (not allowed), Zhang+2023 XP (VizieR unreachable). `results/t8_wb.json`.

### T9. XP distortion propagation (proxy on APOGEE, 2,557 stars with XP) — descriptive
OLS XP = −0.026 + 0.90 Z (rms 0.13). β APOGEE −0.47 ± 0.12, β XP −0.64 ± 0.12 for the same stars (ratio 1.37).
F = β(XP_sim)/β(Z), 200 draws: s=1: 0.90/1.04/1.05 (γ = 0/−0.23/−0.29); s=0.77: 1.10/1.29/1.30; s=0.57: 1.34/1.60/1.62.
Wide β −0.441/F: −0.49 … −0.27 (−0.32 with the empirical ratio). Sign never changes; the constant −0.020 dex LSP offset (not included)
would reduce it further. `results/t9_xp_propagation.json`, script `t9_xp_propagation.py`.

## Addenda 3 and 4 (after the final independent re-review; commits c39c788, 95dbd36)
- T10 heterogeneity: prereg Q 11.7, I² 0.83, τ 0.25, RE −0.48 ± 0.16, HK (−1.20, +0.25); flag-free dedup Q 3.5, I² 0.42, RE −0.38 ± 0.08, HK (−0.73, −0.02).
- T11 boundary (APOGEE): LSP r<0.25 vs non-LSP −0.08 ± 0.13 (898); r 0.25–0.5 −0.80 ± 0.20 (227); 0.5–1 −1.15 ± 0.23 (166);
  dlog r/d[Fe/H] −0.40 ± 0.05; competing pulsation 47/41/32%; P(competing) vs FE +0.51 ± 0.17. f = 0.5 −0.09, f = 0.7 −0.20.
- T12 luminosity: M_Ks bins −0.36…−0.37; ΔK slopes 0/−0.3/−0.62/−0.9 → −0.38/−0.41/−0.45/−0.44; noise in both ×0.98 / ×0.92.
- T13 CR1 (HEALPix 5) SE ratio 0.96 APOGEE, 0.98 GALAH.
- T14 any-period −0.31 ± 0.12; dlog A_LSP/d[Fe/H] −0.16 ± 0.02; dominance | LSP & A_puls>0 −0.33 ± 0.19 (+log A_puls −0.53 ± 0.20).
- T15 ΔK null: spurious β +0.01…+0.02 (sd 0.12) for σ = 0.05–0.20.
- T16 GALAH entry bounds (10,487 giants, 1,399 labelled entrants): −0.76 / +0.38 (uniform fills), −6.3 / +5.3 (metallicity-dependent).

## T17-T18 (pre-registered, addendum 5, commit 23eb437, pushed 07:04:02 UTC before computing; results/t17_18.json)
Deviation: one of 200 draws (DR19 flag-free, primary setting) had a singular design (separated luminosity bin) and was skipped.
Also: the DR19 sample "with flags" is the flag-free 3,112 minus the 185 flagged = 2,927 (label β −0.80 ± 0.13), not the 2,933 of Table 1.
### T17 probabilistic classification (s_A=0.2, s_P=0.1, M=200; MI β ± Rubin SE / soft-label β ± CR1 SE / frac 0.05<p<0.95)
- APOGEE: −0.340 ± 0.127 / −0.339 ± 0.100 / 0.34 (label −0.359 ± 0.115). Range over settings −0.324 to −0.359.
- GALAH: −0.268 ± 0.113 / −0.267 ± 0.088 / 0.37 (label −0.273 ± 0.102).
- DR19 with flags: −0.713 ± 0.141 / −0.712 ± 0.111 / 0.35 (label −0.798 ± 0.127). Range −0.664 to −0.767.
- DR19 flag-free: −0.448 ± 0.117 / −0.447 ± 0.093 / 0.35 (label −0.548 ± 0.105). Range −0.407 to −0.495.
- Combination with DR19 with flags: common −0.408 ± 0.072, Q 6.5, RE −0.430 ± 0.132, HK 95% (−1.02, +0.16) [labels: Q 11.2, RE −0.470, (−1.16, +0.22)].
  With DR19 flag-free: −0.350 ± 0.068, Q 1.2, HK (−0.64, −0.06).
- Verdict by the pre-registered rule: APOGEE "stable" (5% change, interval excludes 0); the pre-registered combination moves 9% (not
  attenuated) but its interval includes 0, so it is not "stable" either. The prediction "attenuated" failed.
### T18 DR19 flags
- (a) no flags −0.548 ± 0.105 (3,112); flag_bad removed −0.815 ± 0.124 (2,936); fe_h_flags removed −0.538 ± 0.110 (3,098); both −0.798 ± 0.127 (2,927).
- (b) DR19−XP robust scatter after per-bin median: flagged 0.184, unflagged 0.109, ratio 1.68; median offset flagged −0.079.
  Per T_eff bin ratio: 3200–3500 1.05 (58 flagged), 3500–3800 1.22 (54), 3800–4500 1.92 (58). Verdict by rule: "flags mark bad [Fe/H];
  flagged (pre-registered) value preferred".
- (c) flagged [Fe/H] replaced by XP + offset: −0.633 ± 0.111 (3,097). (d) FE × flagged +0.63 ± 0.29 (β for unflagged −0.80).
- (e) only flag_bad with T_eff<3500 removed −0.603 ± 0.107; only flag_bad with T_eff≥3500 removed −0.730 ± 0.120.
- Flagged stars: LSP fraction 0.42, median [Fe/H] −0.99, median T_eff 3605 K (unflagged 0.47, −0.55, 3555 K).
