# Results: pulsation-regime switch (PREREG.md) and age proxy (PREREG2.md)

Freeze: PREREG.md commit bcc21b3 (pushed 2026-12-19 04:03:03 UTC); PREREG2.md commit 8b8ac7f (04:05:21 UTC).
(The "written at" times inside the two files were estimates; the freeze records are authoritative.)
Data: GALAH DR4 1,399; DR19 new stars without flags 3,097 (15 GALAH duplicates removed); DR19 flags variant 2,915.
Sanity: y (dominant period is an LSP) equals [A_LSP > A_puls] for 100% of stars in all three samples; baseline dominance
slopes reproduce v4 exactly (GALAH −0.27 ± 0.10, DR19 −0.53 ± 0.11, DR19 flags −0.78 ± 0.13).
Code: `code/switch_test.py`, `code/age_test.py`; outputs `results/results_main.json`, `results/results_age.json`.
Exploratory (not pre-registered): `code/explore_decomp.py`, `code/explore_masking.py` → `results/explore_*.json`.
Note: `t_common.beta` reports `converged: false` on most fits (also in v4); the coefficients are unchanged from v4, the flag
comes from a strict step tolerance with sparse M_Ks bins.

## PREREG.md — verdict P1: **MASKING EXPLAINS IT** (the switch is not in the LSP amplitude)
slope of log10 A_LSP on [Fe/H], at fixed M_Ks (dex per dex):

| | weak pulsators W (0<A_puls<0.03) | strong S (≥0.03) | S predicted by masking alone (S1) | LSP-only L0 |
|---|---|---|---|---|
| GALAH | −0.082 ± 0.020 (403) | −0.003 ± 0.037 (207) | −0.062 ± 0.036 | −0.057 ± 0.030 |
| DR19 no flags | −0.198 ± 0.022 (865) | −0.221 ± 0.048 (484) | −0.185 ± 0.053 | −0.236 ± 0.033 |
| combined | −0.135 ± 0.015 (−9.0σ) | −0.086 ± 0.029 (−2.9σ) | | |

S − W = +0.049 ± 0.033 (1.5σ); S observed − simulated = +0.026 ± 0.042 (0.6σ). Rule: gamma_W < 0 at ≥3σ and
|S − sim| < 2σ → MASKING EXPLAINS IT.
Threshold-free interaction kappa (FE × log A_puls) = +0.164 ± 0.041 (4.0σ) — but see exploratory (a): masking alone gives
+0.055 ± 0.062 (GALAH) and +0.111 ± 0.075 (DR19), so kappa is mostly masking too.
Truncated-regression (selection-corrected) slopes: W −0.267 ± 0.041, S −0.142 ± 0.044 (S still negative at 3.2σ), S − W 2.1σ.
**P4:** common-support S − W = +2.1σ; DR19 flags alone −1.1σ (opposite); GALAH + DR19 flags 1.5σ → "robust" = false (moot).
GALAH and DR19 disagree: GALAH alone looks like a switch (S ≈ 0, 1.2σ above masking), DR19 shows none.

**P2 (artefact D):** slope of log10 A_puls on [Fe/H] (A_puls > 0): −0.178 ± 0.015 (−11.5σ) → artefact D "ruled out as main
cause" (pre-registered rule: delta < 1σ or negative). Field metal-POOR giants pulsate MORE strongly at fixed M_Ks — the opposite
of what D needs, and the opposite of the globular-cluster result from the v4 thread.
By regime: GALAH W −0.009 ± 0.012, S −0.035 ± 0.022; DR19 W −0.088 ± 0.014, S −0.258 ± 0.033.

**P3 (incidence, descriptive):** logit has_LSP on [Fe/H]: W −0.75 ± 0.12, S +0.41 ± 0.14, S − W +6.4σ. Exploratory (b):
adding log A_puls (which sets the detection threshold) takes DR19 S from +0.50 ± 0.22 to +0.05 ± 0.23; GALAH S stays
+0.28 ± 0.18. So the incidence reversal is also largely masking.

## Exploratory decomposition (not pre-registered)
Dominance means A_LSP > A_puls, so its metallicity slope follows (gamma − delta):

| | gamma − delta (bootstrap) | dominance beta, same stars |
|---|---|---|
| GALAH W | −0.073 ± 0.018 | −0.74 ± 0.16 |
| GALAH S | +0.032 ± 0.038 | +0.27 ± 0.19 |
| DR19 W | −0.110 ± 0.020 | −1.36 ± 0.18 |
| DR19 S | +0.037 ± 0.051 | +0.15 ± 0.23 |

The sign of (gamma − delta) matches the dominance slope in all four cells. Reading: the v4 "switch" in dominance happens because,
in strong pulsators, the ordinary pulsation amplitude grows toward low [Fe/H] about as fast as the LSP amplitude does, so the
LSP does not win more often. The LSP amplitude itself keeps its metallicity dependence in both regimes (after masking).
Caveat: delta inside S is measured on a range-restricted A_puls (≥ 0.03), which biases it.

## PREREG2.md — verdict Q1: **INCONCLUSIVE** (no support for an age/mass explanation)
theta ([O/Fe] coefficient in the dominance logit) = +0.43 ± 0.28 (1.5σ, right sign but weak); |beta_FE| changes by −2%
(−0.417 → −0.425). GALAH alone: beta_FE −0.26 → −0.08 with [O/Fe] (but r(FE, OFE) = −0.79, strongly collinear); DR19 alone:
−0.64 → −0.62 (r = −0.14). Q2 [O/Fe] on log A_LSP: −0.115 ± 0.052; Q3 on log A_puls: −0.182 ± 0.055 — both the OPPOSITE sign
of H-age. Not supportive.

## What this means for the paper
1. The metallicity dependence lives in the LSP amplitude itself and is present in weak, strong and LSP-only giants; it is not a
   "who wins the amplitude contest" artefact (P2 goes the other way). This answers part of the referee's selection worry.
2. The "switch-off in strong pulsators" is not a new physical regime: it is masking plus the pulsation amplitude's own
   metallicity dependence. H-switch as a physical claim is not supported.
3. Open and possibly important: field metal-poor giants pulsate more strongly (both surveys, >10σ combined), while in globular
   clusters metal-rich giants do. An age/mass proxy ([O/Fe]) does not explain it. Gaia G-band amplitude depends on TiO
   absorption and temperature, so a band effect must be excluded before any physical claim.
4. Not modelled: Gaia LPV catalogue entry (an amplitude-dependent selection). It can shape all amplitude–[Fe/H] slopes here.

## APOGEE hold-out (PREREG.md §4, same script) — run 2026-12-19 ~04:22 UTC
Input: rebuilt from the 天文 library table `stage4_apogee/stage4_apogee_stars.parquet` (REPRODUCIBILITY.md route 2',
APOGEE DR17 × Gaia DR4 LPV score>=3, 9,240 rows) + Gaia DR4 Fourier arrays re-fetched by source_id
(`code/build_apogee.py` → `inputs/apogee_build.parquet`). Deviation from PREREG.md: the registered input was the audit's
`build_fresh.parquet` (33 MB, not transferable to this session; data.sdss.org resets every connection here). Route 2' gives
the paper's sample exactly: 2,723 stars, 1,291 LSP-dominant, beta = −0.359 ± 0.115 (paper −0.36 ± 0.12, 2,723); y matches
the dominance recomputed from the arrays for 100%. The A_puls-regime quantities had not been computed for APOGEE before.

| APOGEE | value |
|---|---|
| gamma_W (617 has_LSP) | −0.182 ± 0.029 (−6.2σ) |
| gamma_S (546) | −0.143 ± 0.036 (−3.9σ) |
| gamma_L0 (585) | −0.114 ± 0.037 |
| S − W | +0.039 ± 0.047 (0.8σ) |
| S observed − masking simulation | +0.024 ± 0.039 (0.6σ) |
| selection-corrected (truncated) W / S | −0.191 ± 0.012 / −0.231 ± 0.062 (S − W −0.6σ) |
| P2 delta (log A_puls on [Fe/H], A_puls>0) | −0.213 ± 0.025 (−8.5σ) |
| P3 incidence W / S | −1.09 ± 0.20 / +0.53 ± 0.20 |
Verdict (same rules): **MASKING EXPLAINS IT**; P2 "ruled out as main cause". Hold-out confirmation rule (S − W > 0 at ≥2σ
with W < 0 at ≥2σ): **not met** → the hold-out does not confirm a physical switch; it confirms the GALAH+DR19 verdict.
(The P4 block printed for the APOGEE run is meaningless — the GALAH/DR19 variants do not exist there.)

## PREREG3.md — GALAH vs DR19 discrepancy (frozen d22b9e4, 04:23:30 UTC)
Baseline Delta0 = gamma_S(GALAH) − gamma_S(DR19) = +0.218 ± 0.060 (3.6σ); W regime +0.116 ± 0.030 (3.9σ).
- **C1 (metallicity scale/noise): EXPLAINS.** Same stars (with XP): survey [Fe/H] Delta = +0.219 ± 0.063 (3.5σ);
  with Gaia XP [M/H] Delta = +0.102 ± 0.081 (1.3σ), 47% of baseline. W regime with XP: +0.024 ± 0.033 (0.7σ).
- C2 (composition reweighting, n_eff 217, 11% of GALAH S stars in cells without DR19): Delta +0.181 ± 0.076 (2.4σ) —
  DOES NOT EXPLAIN.
- C3 (common range −1.0…+0.3): Delta +0.530 ± 0.103 — DOES NOT EXPLAIN (gets worse).
- C4 (chance): three-survey chi2 = 14.5, p = 0.0007 — "not chance".
Descriptive: GALAH [Fe/H] − XP robust scatter 0.34 dex overall (DR19 0.11), 0.94 dex for Teff < 3500 K, 0.39 dex at
3500–3800 K, 0.20 dex above 3800 K, while GALAH's quoted e_fe_h is 0.05–0.06. The spread of GALAH [Fe/H] among S LSP stars is
0.60 dex vs 0.27 (DR19). This is classical regression dilution.

### Exploratory (not pre-registered): all three surveys on the XP scale (same stars as above)
gamma_S: GALAH −0.146 ± 0.069, DR19 −0.248 ± 0.042, APOGEE −0.128 ± 0.041 → mean −0.180 ± 0.027, chi2 4.5 (p = 0.11).
gamma_W: −0.158 ± 0.024, −0.183 ± 0.023, −0.193 ± 0.031 → mean −0.176 ± 0.015, chi2 0.9 (p = 0.63).
On one common metallicity scale the three surveys agree, and W and S are the same (S − W = −0.004 ± 0.031): no switch.
(On survey scales: S chi2 12.8, p = 0.002; W chi2 19.0, p = 8e-5.)

### Consequences for v4 (suggestions, not applied)
1. GALAH survey [Fe/H] is too noisy for these cool giants (worst below 3500 K) → GALAH's survey-scale slopes are diluted.
   This is a likely reason for GALAH's weaker dominance beta (−0.27 vs XP on the same stars −0.54, v4 T5) and for the
   GALAH T_eff <= 3500 K value +0.13 ± 0.31 in v4 T1.
2. The LSP-amplitude metallicity slope is about −0.18 dex per dex in every pulsation regime and every survey once one
   metallicity scale is used.

## PREREG4.md — five hypotheses (frozen 9cf2062, 04:32:08 UTC), run ~04:36 UTC. Metallicity = Gaia XP [M/H] (primary)
Bonferroni per PREREG4: |z| >= 2.58. Coordinator/F's discovery bar (added after freezing, stricter, applied on top):
corrected over ALL decision tests so far (PREREG1 P1, P2; PREREG2 Q1; PREREG3 C1–C4; PREREG4 H1–H6 = 12) → |z| >= 2.86,
AND the same sign at p < 0.05 in at least two independent surveys.

| | combined (XP) | z | per-survey z (GALAH, DR19, APOGEE) | verdict (PREREG4) | discovery bar |
|---|---|---|---|---|---|
| H1 log(P_LSP/P_puls) on [M/H] | +0.045 ± 0.015 | +3.0 | 0.5, 0.7, 4.1 | ratio depends on metallicity | fails (one survey) |
| H5 log P_LSP on [M/H] | +0.032 ± 0.009 | +3.4 | 0.0, 0.1, 5.6 | supported | fails (one survey; het chi2 19.8) |
| H2 has-harmonic logit | — | — | — | **not testable**: every Gaia DR4 Fourier model carries a 2f term (fraction 1.00) | — |
| H3 K−W3 on [M/H] (+T_eff) | −0.394 ± 0.032 mag/dex | −12.2 | −6.0, −8.6, −6.7 | **dust rises toward LOW metallicity** | **passes** |
| H6 log A_RV,LSP on [M/H] | −0.166 ± 0.014 | −12.0 | −8.7, −7.2, −4.8 | RV follows brightness | passes |
| H6 log A_G (same stars) | −0.121 ± 0.026 | −4.7 | −2.1, −2.5, −3.8 | | |
| H6 b_RV − b_G | −0.055 ± 0.021 | −2.6 | −3.9, −1.3, +1.3 | (RV at least as steep) | |
Secondary (survey [Fe/H]): same verdicts; H3 −0.171 ± 0.022 (z −7.9; GALAH −2.9, DR19 −9.3, APOGEE −6.8).
H2 descriptive (A(2f)/A(f), log): −0.023 ± 0.013 (z −1.8) — metal-poor LSPs slightly less sinusoidal, not significant.
H3 secondary: adding E to log A_LSP ~ [M/H] reduces the [M/H] slope from −0.17/−0.18/−0.24 to −0.10/−0.14/−0.19 (GALAH,
DR19, APOGEE): part of the amplitude–metallicity link goes with the infrared excess.
Sample sizes (has_LSP with XP): GALAH 850, DR19 1,909, APOGEE 1,646; H3 subsets 373/601/422; H6 284/441/334.
Caveats: the WISE table covers only the Gaia-RV subset (bright stars); K−W3 can carry photospheric/molecular colour terms
not fully removed by a linear T_eff; Gaia RV amplitudes are published only where detected (truncation, like the photometry).

Reading: two results pass the strict bar. (1) Metal-poor LSP giants show MORE mid-IR excess (dust) at fixed luminosity and
temperature — the opposite of the usual "dust needs metals". (2) The LSP radial-velocity amplitude rises toward low
metallicity at least as steeply as the brightness amplitude — the metallicity effect is not only in the light, which argues
against "a companion of fixed size plus metallicity-dependent obscuration" and fits an intrinsic (envelope/atmosphere) origin.
Both need the confounders of cycle 2 checked before being called surprising.

## PREREG5.md — cycle 2: the dust trend (frozen 590a218, 04:34:17 UTC). Bar: |z| >= 2.96 (16 tests cumulative)
| | combined | z | per-survey z (GALAH, DR19, APOGEE) | verdict |
|---|---|---|---|---|
| K1 E on [M/H], same stars, without log A_puls | −0.354 ± 0.035 | −10.1 | −4.6, −6.8, −6.3 | |
| K1 with log A_puls | −0.173 ± 0.038 | −4.6 | −1.5, −2.1, −4.3 | **partly** (51% drop, still significant) |
| K1 log A_puls coefficient | +0.213 ± 0.040 | +5.3 | 5.3, 3.6, 1.8 | |
| K2 interaction LSP × [M/H] | +0.098 ± 0.030 | +3.3 | 1.5, 1.8, 3.3 | undetermined by the rule; the trend is WEAKER in LSP stars |
| K2 main effect (non-LSP LPVs) | −0.465 ± 0.034 | −13.8 | −7.6, −9.8, −7.0 | → the dust–metallicity anti-correlation is general to LPVs |
| K3 E on log A_LSP (+[M/H], T_eff) | +0.252 ± 0.024 mag/dex | +10.4 | 7.3, 5.3, 5.5 | **supported** (passes discovery bar) |
| K3 [M/H] in the same fit | −0.178 ± 0.033 | −5.5 | −2.3, −4.1, −3.5 | |
| K4 E on [M/H] with J−K instead of T_eff | −0.239 ± 0.025 | −9.5 | −5.3, −6.3, −5.1 | **robust** |
Reading: about half of "metal-poor LPVs are dustier" goes with their stronger pulsation; the rest remains. It is a property
of LPVs in general, not of LSP stars (non-LSP LPVs show it more strongly). Larger LSP amplitude goes with more dust at fixed
[M/H] and T_eff (consistent with Wood & Nicholls 2009 and the dusty-cloud picture, so this part is not new by itself).

## PREREG6.md — cycle 3: dust or photosphere? (frozen 2a9327f, 04:36:25 UTC). Bar: |z| >= 3.02 (20 tests cumulative)
| | combined | z | per-survey z (GALAH, DR19, APOGEE) | verdict |
|---|---|---|---|---|
| N1 interaction [M/H] × log A_tot | −0.073 ± 0.034 | −2.2 | +1.1, −3.0, −3.0 | dust-like: **not shown** at the bar |
| N1 slope in lowest A_tot tercile | −0.022 ± 0.012 | −1.8 | −2.5, +0.8, +1.0 | photospheric part: **not shown** |
| N1 middle / highest tercile | −0.118 ± 0.028 / −0.407 ± 0.060 | −4.2 / −6.8 | | (descriptive: trend grows with amplitude) |
| N2 slope of K−W3 / K−W1 on [M/H] | −0.404 ± 0.027 / −0.007 ± 0.011 | −15.0 / −0.7 | | |
| N2 difference | −0.391 ± 0.024 | −16.2 | −8.1, −11.1, −9.2 | **excess beyond 3.4 µm** (passes bar) |
| N3 LSP-only stars: K−W3 on log A_LSP | +0.283 ± 0.052 | +5.4 | 3.6, 3.8, 1.7 | **LSP amplitude carries dust** (passes bar, 2 surveys) |
| N4 log A_LSP / log A_puls (both in) | +0.142 ± 0.034 / +0.072 ± 0.044 | +4.2 / +1.6 | 1.2, 1.2, 4.0 / 3.2, 2.7, −0.5 | LSP adds beyond pulsation (PREREG rule met; discovery bar not: one survey) |
Tercile edges (log10 A_tot): −1.633, −1.292.
Reading: the metal-poor colour excess appears only at 12 µm (not at 3.4 µm) and grows with variability amplitude, vanishing in
the least variable third. That is what circumstellar silicate dust predicts and not what a photospheric SiO/H2O band effect
predicts (which would not need variability) — although the formal interaction test missed the strict bar (−2.2σ).
In stars whose only Gaia period is the LSP, dust rises with LSP amplitude (two surveys individually ≥3.6σ).
Open alternative that none of this excludes: the metallicity READOUT itself could be lowered in strongly variable, dusty
stars (extended atmospheres, veiling). That is cycle 4.

## PREREG7.md — cycle 4: height above the plane |Z| as a spectrum-free test (frozen 6879be4, 04:37:37 UTC). Bar |z| >= 3.08
First stage (XP [M/H] on |Z|) is strong in every outcome sample (z −13.6 … −28.5; all surveys individually < −5.8).
| outcome | R = slope on |Z| (per kpc) | z | per-survey z | R predicted = O × F | O (slope on [M/H]) | IV = R/F | verdict |
|---|---|---|---|---|---|---|---|
| Y1 K−W3 (+T_eff) | +0.013 ± 0.008 | +1.6 | 2.1, 1.0, −0.1 | +0.043 | −0.416 ± 0.028 | −0.13 ± 0.08 | INCONCLUSIVE (weaker than predicted) |
| Y2 log A_puls | +0.062 ± 0.006 | +10.1 | 3.2, 6.8, 6.9 | +0.044 | −0.305 ± 0.017 | −0.43 ± 0.05 | **REAL POPULATION EFFECT** |
| Y3 log A_LSP | +0.059 ± 0.007 | +8.2 | 4.0, 6.1, 4.0 | +0.042 | −0.277 ± 0.016 | −0.39 ± 0.05 | **REAL POPULATION EFFECT** |
| Y4 LSP dominance (logit) | +0.073 ± 0.036 | +2.0 | 2.3, 1.1, 0.5 | +0.084 | −0.573 ± 0.086 | −0.50 ± 0.25 | INCONCLUSIVE (matches prediction, underpowered) |
Median |Z|: GALAH 0.95, DR19 0.70, APOGEE 0.98 kpc. n = 1,169 / 2,738 / 2,167.
Reading: giants farther from the plane (metal-poorer, older) have larger LSP and pulsation amplitudes, by at least the amount
the metallicity slopes predict (the IV estimates are steeper than OLS by ~2.4σ, hinting that age/mass adds). The amplitude
results are therefore not a metallicity-readout artefact. The dust (K−W3) trend is much weaker along |Z| than its metallicity
slope predicts — part of it may be a readout effect or masked by extinction near the plane (cycle 5).
**Caveat found after the run:** |Z| = d·|sin b| grows with distance, and Gaia needs larger amplitudes to classify fainter
(more distant) stars as LPVs. That selection alone could make amplitudes rise with |Z|. Cycle 5 controls distance.

## PREREG8.md — cycle 5: distance and extinction controls (frozen 07fb7b7, 04:38:33 UTC). Bar |z| >= 3.13
| outcome | R_d (|Z| slope at fixed log d) | z | per-survey z | log d coefficient | verdict |
|---|---|---|---|---|---|
| D1 log A_puls | +0.118 ± 0.007 | +16.5 | 2.8, 11.4, 12.1 | −0.481 ± 0.034 | SURVIVES |
| D2 log A_LSP | +0.109 ± 0.008 | +13.0 | 3.7, 9.9, 8.0 | −0.452 ± 0.039 | SURVIVES |
| D3 K−W3 (+T_eff, extinction) | +0.083 ± 0.011 | +7.8 | 1.2, 6.0, 6.9 | +0.023 ± 0.050 | SURVIVES |
| D4 LSP dominance | +0.049 ± 0.043 | +1.1 | 1.8, 0.7, 0.1 | +0.131 ± 0.198 | INCONCLUSIVE |
First stages all < −15σ. The faintness selection cannot be the cause: at fixed height, MORE distant stars have SMALLER
amplitudes (log d coefficient negative), the opposite of what the detection threshold would do; and the height slopes grow.
With extinction controlled, the dust trend along |Z| appears (z +7.8), so cycle 4's weak dust result was extinction near the
plane.
**New caveat found:** at fixed distance, |Z| tracks |sin b|, i.e. how crowded the sky is. Blended light from neighbours dilutes
measured amplitudes near the plane, and so does distance (more blending) — which fits the negative log d coefficient. Pure
dilution would raise A_LSP and A_puls by the same factor and leave their ratio, and LSP dominance, unchanged; dominance indeed
shows no significant |Z| trend (D4). Cycle 6 uses a proxy that is not tied to position on the sky (space velocity) and an
outcome that dilution cannot change (log A_LSP/A_puls).

## PREREG9.md — cycle 6: kinematic proxy (frozen f01ebf8, 04:39:33 UTC; Gaia DR3 kinematics fetched after). Bar |z| >= 3.17
Stars with Gaia DR3 RV: GALAH 1,284, DR19 2,928, APOGEE 2,414 (median V_pec 110, 63, 67 km/s). V in units of 100 km/s.
| outcome | F ([M/H] on V) | R (outcome on V) | z | per-survey z | R_pred (×se) | O | IV | verdict |
|---|---|---|---|---|---|---|---|---|
| G1 log(A_LSP/A_puls) — dilution-immune | −0.207 ± 0.008 | +0.024 ± 0.005 | +5.0 | 3.5, 3.0, 2.1 | +0.019 (4.0) | −0.093 | −0.12 | **REAL POPULATION EFFECT** |
| G2 log A_LSP | −0.220 ± 0.006 | +0.057 ± 0.005 | +11.3 | 4.6, 5.2, 9.3 | +0.047 (9.3) | −0.215 | −0.26 | **REAL** |
| G3 log A_puls | −0.207 ± 0.006 | +0.078 ± 0.005 | +14.7 | 6.2, 6.5, 12.2 | +0.051 (9.7) | −0.248 | −0.38 | **REAL** |
| G4 K−W3 (+T_eff, extinction) | −0.135 ± 0.007 | +0.061 ± 0.007 | +8.6 | 3.7, 5.9, 6.4 | +0.050 (7.1) | −0.372 | −0.45 | **REAL** |
All four pass the discovery bar (combined above 3.17σ after 32 tests; each survey individually significant, same sign).
Reading: kinematically old/metal-poor giants — identified without using their spectra or their position on the sky — have
larger LSP amplitudes, larger pulsation amplitudes, more 12-µm dust, and LSPs that are larger RELATIVE to their pulsation
(a ratio that blending cannot change). The size of each effect is what the metallicity slopes predict (IV ≈ O within
~1.5×). So the LSP–metallicity relation of the paper is a real property of the stellar population, not a spectroscopic
readout artefact or a crowding effect. Kinematics cannot separate metallicity from age/mass (old stars are both).

## Method-choice record
Cycle 4 (|Z|) and cycle 5 (|Z| with distance/extinction) raised the crowding caveat; the kinematic proxy of cycle 6 was chosen
after seeing those results. This is a re-choice of method after looking at data. All tests of cycles 4–7 are included in
the cumulative count, so the significance thresholds already pay for it (count to PREREG11: 48 decision tests).

## PREREG10 + PREREG11 — cycle 7 (frozen cfa7aa7 04:43:06 and d611932 04:43:25 UTC). Bars |z| >= 3.23 / 3.28
**Part A — kinematics with log d and |sin b| controlled** (V slope per 100 km/s):
G1 log(A_LSP/A_puls) +0.016 ± 0.006 (z +2.7; 1.5, 2.0, 1.2) INCONCLUSIVE · G2 log A_LSP +0.047 ± 0.006 (z +7.8) SURVIVES ·
G3 log A_puls +0.077 ± 0.006 (z +12.4) SURVIVES · G4 K−W3 +0.030 ± 0.008 (z +3.6; 2.7, 0.3, 3.8) SURVIVES.

**PREREG11 — joint fit Y ~ [M/H] + V_pec (all three surveys):**
| outcome | b_M at fixed V | per-survey z | b_V at fixed [M/H] | per-survey z | [M/H] alone | verdicts |
|---|---|---|---|---|---|---|
| G1 log(A_LSP/A_puls) | −0.083 ± 0.017 (z −4.9) | −2.5, −2.5, −3.5 | +0.007 ± 0.006 (+1.2) | 0.9, 0.8, 0.3 | −0.093 | metallicity ✓, age/mass ✗ |
| G2 log A_LSP | −0.203 ± 0.017 (−12.1) | −5.9, −11.7, −3.7 | +0.017 ± 0.006 (+2.7) | −0.3, −3.1, 6.4 | −0.215 | metallicity ✓, age/mass ✗ |
| G3 log A_puls | −0.207 ± 0.017 (−11.9) | −5.5, −11.4, −3.8 | +0.043 ± 0.006 (+7.1) | 0.6, −1.1, 10.2 | −0.248 | metallicity ✓, age/mass ✓ (APOGEE-driven) |
| G4 K−W3 | −0.359 ± 0.028 (−12.9) | −7.2, −7.5, −8.1 | +0.018 ± 0.008 (+2.4) | −0.2, 2.2, 2.6 | −0.372 | metallicity ✓, age/mass ✗ |
All four metallicity effects pass the discovery bar (≥3.28σ combined, every survey individually significant, same sign).
At fixed metallicity, kinematic age adds nothing significant except for the pulsation amplitude (and that only in APOGEE).

**Part B — APOGEE astroNN age** (one survey; cannot meet the two-survey bar): [M/H] at fixed log age:
G1 −0.109 ± 0.025 (z −4.4), G2 −0.398 ± 0.031 (−12.8), G3 −0.385 ± 0.029 (−13.3), G4 −0.520 ± 0.054 (−9.6) → all
"METALLICITY ITSELF". Age coefficients: G2 +0.74, G3 +0.67 (both ~13σ), G1 +0.05 (1.3σ), G4 −0.03 (−0.6σ). Caveat: astroNN
ages correlate POSITIVELY with XP [M/H] here (r = +0.4…+0.5), which is unphysical for a real age; they are unreliable for
luminous LPVs, so Part B is weak evidence on age, but it does not remove the metallicity coefficients.

### Where this leaves the claims (as of cycle 7)
1. **LSP amplitude, LSP-to-pulsation amplitude ratio and 12-µm excess all rise toward low metallicity, at fixed luminosity,
   at fixed kinematics, in three surveys.** The kinematic proxy shows the population effect is real (cycle 6), and the joint fit
   shows it is carried by metallicity, not by kinematic age (cycle 7).
2. **Surprising part:** the mid-infrared (12 µm) excess of field LPVs is LARGER at LOW metallicity (−0.36 mag per dex at fixed
   kinematics, T_eff, extinction and M_Ks), while dust production is usually expected to fall with metallicity (e.g. Sloan et
   al. 2008 for O-rich stars in the Magellanic Clouds). It vanishes in the least variable stars and is absent at 3.4 µm (cycle
   3), as circumstellar silicate dust would be, but the formal amplitude-interaction test missed the strict bar (−2.2σ), and a
   photospheric explanation in the W3 band is not fully excluded.
3. Remaining alternative not excluded: part of the measured [M/H] slope could still be a readout bias in dusty variable stars;
   the kinematic size checks (IV ≈ O) limit how large that part can be but do not set it to zero.

## PREREG12.md — cycle 8: out-of-sample replication and 22 µm (frozen 2b5a6ea, 04:45:29 UTC; AllWISE fetched after). Bar |z| >= 3.30
New stars (not in the 天文 WISE subset) with good W3: GALAH 689, DR19 1,914, APOGEE 1,690. Good W4 (all stars): 1,062 / 2,483 / 2,134.
| test | combined slope on [M/H] | z | per-survey z | verdict |
|---|---|---|---|---|
| O1 K−W3, new stars only | −0.271 ± 0.013 mag/dex | −20.3 | −6.6, −16.4, −11.1 | **REPLICATED** |
| O2 K−W4 (22 µm), all stars | −0.581 ± 0.024 | −24.5 | −9.0, −16.8, −16.0 | **DUST CONTINUUM SHOWS IT** |
| O3 [M/H] × log A_tot, new stars | −0.154 ± 0.027 | −5.8 | −2.2, −5.3, −2.3 | **DUST-LIKE** |
| O4 lowest-amplitude third, new stars | −0.034 ± 0.007 | −4.8 | −2.9, −4.1, −0.9 | PHOTOSPHERIC (or low-dust) PART PRESENT |
| (descriptive) middle / highest third | −0.058 ± 0.015 / −0.335 ± 0.035 | −3.9 / −9.5 | | |
| (descriptive) K−W3 all stars, AllWISE | −0.325 ± 0.013 | −25.2 | −9.6, −18.7, −14.6 | |
Tercile edges (new stars, log10 A_tot): −1.780, −1.466.
Reading: the result replicates in about 4,300 stars never used before, at 22 µm it is twice as strong as at 12 µm (as warm dust
continuum would be), and it grows tenfold from the least to the most variable third. A small residual (−0.03 mag/dex) in the
least variable stars is either photospheric or a little dust. Unexamined confounder: carbon stars (more common at low
metallicity, very dusty). APOGEE already removes C-rich stars ([C/Fe]−[O/Fe] > 0.2) and shows the effect; GALAH and DR19 have
not been cleaned yet (cycle 9).

## PREREG13.md — cycle 9: carbon stars, variability, kinematics (frozen 807630f, 04:47:57 UTC). Bar |z| >= 3.32
O-rich stars with good W4: GALAH 888 (260 removed as C-rich or without C/O), DR19 1,967 (589 removed), APOGEE 2,134.
| test (K−W4, O-rich) | [M/H] coefficient | z | per-survey z | verdict |
|---|---|---|---|---|
| C1 O-rich only | −0.607 ± 0.026 mag/dex | −23.3 | −9.2, −14.9, −16.0 | **O-RICH STARS SHOW IT** |
| C2 + log A_tot | −0.221 ± 0.029 | −7.5 | −2.3, −4.5, −6.4 | **MORE DUST PER UNIT VARIABILITY AT LOW [M/H]** |
| (C2 log A_tot coefficient) | +0.439 ± 0.026 | +17.1 | 9.2, 9.5, 10.9 | |
| C3 + V_pec | −0.589 ± 0.028 | −20.7 | −7.7, −12.8, −14.9 | **METALLICITY AT FIXED KINEMATICS** |
| (descriptive) W3−W4 on [M/H] | −0.239 ± 0.015 | −16.4 | | redder dust colour at low [M/H] |
Reading: carbon stars do not carry it. Oxygen-rich field LPVs at fixed luminosity, temperature, extinction, kinematics and even
fixed variability amplitude show more 22-µm excess at lower metallicity. Theory for O-rich dust expects the opposite (dust needs
Si, Al: e.g. Ferrarotti & Gail 2006; Mattsson et al. 2015), and Magellanic-Cloud samples show less O-rich dust at low Z (Sloan
et al. 2008). Literature also finds O-rich mass-loss rates nearly independent of metallicity from half to twice solar (Goldman
et al. 2017) and dust around metal-poor M-type stars in dwarf galaxies (Boyer et al. 2017; Jones et al. 2018). Remaining
alternative: dust lowering the metallicity READOUT (cycle 10).

### Correction to cycle 9 (found during cycle 10)
Two data problems were found while running cycle 10: (a) one DR19 star has a sentinel K_s magnitude (−999999), and (b) the
kinematic map used in cycle 9 had not applied PREREG9's V_pec < 500 km/s rule, leaving extreme V outliers in APOGEE.
(a) had no effect on any earlier slope (the star sits alone in its own M_Ks bin, whose dummy absorbs it) but breaks fits where
K−W4 is a covariate; it is now dropped. (b) affected only C3: corrected C3 = −0.559 ± 0.030 (z −18.6; −7.7, −12.7, −11.6),
was −0.589 ± 0.028. Verdict unchanged. C1/C2 unchanged.

## PREREG14.md — cycle 10: could dust lower the measured metallicity? (frozen 931859c, 04:49:02 UTC). Bar |z| >= 3.34
O-rich stars, K−W4.
| test | value | z | per-survey z | verdict |
|---|---|---|---|---|
| R1 K−W4 on V_pec (log d, |sin b| controlled) | +0.038 ± 0.008 per 100 km/s | +4.95 | 3.7, −0.3, 5.1 | **REAL POPULATION GRADIENT** (2 surveys) |
| R1 first stage XP [M/H] on V_pec | −0.103 ± 0.005 | −21.7 | | |
| R1 IV = R/F vs O | −0.37 ± 0.08 vs −0.58 ± 0.03 | | | IV/O = 0.63 |
| R2 (XP − survey [Fe/H]) on K−W4 | +0.013 ± 0.007 | +1.7 | −1.9, 0.4, 2.5 | no readout bias detected (sign opposite to a dust bias) |
| R3 K−W4 on survey [Fe/H] | −0.378 ± 0.021 | −18.0 | −3.2, −14.9, −17.6 | **SEEN WITH SPECTROSCOPIC [Fe/H]** |
Reading: the dust–metallicity gradient appears with a spectrum-free proxy (kinematics, at fixed distance and latitude), with
both XP and spectroscopic metallicities, and the XP−spectroscopy difference does not track dust. The kinematic size is about
60% of what the XP slope predicts, so at most roughly 40% of the measured slope could come from readout effects or from
kinematics tracing [M/H] imperfectly; the rest is a real population gradient.

## PREREG15.md — cycle 11: dust composition (frozen 58062ce, 04:52:18 UTC). Bar |z| >= 3.35
Silicate index Si = (K−W3) − 0.737 (K−W4), O-rich, with K−W4 held fixed. n = 849 / 1,889 / 1,991 (dusty half 262 / 1,023 / 1,079).
S1 all: [M/H] coefficient −0.079 ± 0.008 (z −9.4; −2.4, −4.3, −8.2) → **MORE SILICATE AT LOW [M/H]**.
S2 dusty half: −0.094 ± 0.011 (z −8.7; −2.7, −4.4, −7.0) → **MORE SILICATE AT LOW [M/H]**.
Reading: the iron-dust idea (McDonald et al. 2011, featureless excess in metal-poor ω Cen giants) is **not supported** for
these field stars: at fixed total excess, metal-poor stars show relatively MORE 12-µm (silicate-band) emission. Caveat: the
index also contains photospheric colour terms (SiO, water) that T_eff does not fully remove; and our stars are mostly
[M/H] > −1, more metal-rich than ω Cen's iron-dust stars ([Fe/H] < −1).

## Literature check (searched 2026-12-19 ~04:55 UTC; arXiv/ADS abstracts read, not full texts)
- Globular clusters: dusty mass loss "largely independent of metallicity" (McDonald & van Loon 2007, arXiv:0710.1491; Origlia et
  al. 2002, astro-ph/0201445); Origlia et al. 2014 (arXiv:1403.4096): mass-loss rate slowly INCREASES toward low metallicity,
  but the fraction of stars losing mass rises with metallicity, so total mass loss rises mildly with [Fe/H]; Sloan et al. 2010
  (arXiv:1006.5016): GC LPV dust mass-loss rate depends on metallicity (clearest when split by dust type); McDonald et al. 2011
  (arXiv:1104.5155): metal-poor ω Cen stars show featureless (iron) excess, silicates only in the more metal-rich ones.
- Magellanic Clouds: O-rich dust production falls with metallicity (Sloan et al. 2008, Magellanic zoo); O-rich mass-loss rate
  nearly metallicity-independent between half and twice solar (Goldman et al. 2017, arXiv:1610.05761).
- Dwarf galaxies: dust around metal-poor M-type stars exists (Boyer et al. 2017, arXiv:1711.02129; Jones et al. 2018,
  arXiv:1712.06594), against models.
- Theory: O-rich dust efficiency should fall with metallicity (Ferrarotti & Gail 2006; Mattsson et al. 2015, arXiv:1505.04811).
- I found no study reporting that, at fixed luminosity, temperature and variability, Milky Way field O-rich LPVs are dustier at
  lower [M/H]. The nearest results (Origlia 2014's per-star rate, the ω Cen and dwarf-galaxy detections) are compatible with
  "metal-poor stars can be dusty" but not with the sign we find at fixed variability. The search covered abstracts only and
  may have missed work; this must be re-checked before any claim.

## PREREG16.md — cycle 12: saturation, blending, fixed period (frozen 29881bb, 04:53:21 UTC). Bar |z| >= 3.36
Deviation (data availability): the Gaia-archive AllWISE table has no w3sat/w4sat/nb columns, so Q1 uses w4mpro >= −0.4
(the W4 saturation limit), ext_flag == 0 (point-like) and the existing W4 cc_flags '0' cut; "nb == 1" and "w4sat == 0" could
not be applied. Removed: saturated 0 / 0 / 0, extended 68 / 75 / 157 (GALAH, DR19, APOGEE).
| test (O-rich, K−W4) | [M/H] coefficient | z | per-survey z | verdict |
|---|---|---|---|---|
| Q1 clean photometry | −0.598 ± 0.026 | −23.3 | −8.3, −16.0, −15.3 | **SURVIVES** |
| Q2 + log P_dom | −0.589 ± 0.026 | −22.7 | −9.0, −14.6, −15.5 | **SURVIVES** (log P_dom coefficient +0.058 ± 0.010) |
| Q3 clean + log P_dom + log A_tot | −0.216 ± 0.030 | −7.3 | −2.2, −4.3, −6.1 | **SURVIVES** |
Readout share (from PREREG14 R1): IV/O = 0.63, 95% interval [0.37, 0.90] → between ~10% and ~63% of the measured [M/H] slope
could come from readout effects (or from kinematics tracing [M/H] imperfectly); at least ~37% is a real population gradient.

## Status of the candidate finding after 12 cycles (63 decision tests)
"In Milky Way field oxygen-rich long-period variables, the mid-infrared (12 and 22 µm) excess rises toward LOW metallicity, at
fixed luminosity (M_K), temperature, extinction, pulsation period and variability amplitude, and at fixed kinematics."
Passed: three surveys individually; out-of-sample stars; 22 µm; O-rich only; clean photometry; kinematic (spectrum-free)
gradient in two surveys; XP and spectroscopic metallicities; no XP−spectroscopy drift with dust.
Not yet excluded: part (≤ ~60%) of the slope being a metallicity-readout effect; residual photospheric terms in W3 (W4 result
is cleaner); selection into the Gaia LPV catalogue (lsp-entry thread); literature checked at abstract level only.

## PREREG17.md — cycle 13 (frozen 1dcc6a5, 05:07:56 UTC). Bar |z| >= 3.38
| test (O-rich, K−W4) | [M/H] slope | z | per-survey z | verdict |
|---|---|---|---|---|
| T1 parallax/error >= 10 (548 / 641 / 1,570) | −0.446 ± 0.030 | −14.7 | −6.1, −6.8, −12.2 | **SURVIVES** |
| T2 least variable third (339 / 678 / 646) | +0.006 ± 0.032 | +0.2 | 0.7, −0.9, 0.1 | no photospheric/low-dust part at 22 µm |
| (descriptive) most variable third | −0.692 ± 0.062 | −11.2 | −3.4, −5.6, −9.7 | low/high ratio −0.01 |
| T3 thin slab |Z| < 0.3 kpc (59 / 403 / 338) | −0.296 ± 0.055 | −5.4 | −2.4, −4.9, −2.1 | **SURVIVES IN THE THIN DISC** |
Reading: at 22 µm the trend is exactly zero in the least variable stars and large in the most variable ones — a photospheric
colour effect would not do that, circumstellar dust made by pulsation-driven mass loss would. It does not come from noisy
parallaxes, and it is present inside the thin disc alone (not just thick-disc/halo mixing).

## PREREG18.md — cycle 14: radial-gradient instrument (frozen db9fa1c, 05:08:33 UTC)
Verdict for both G1 (K−W4) and G2 (log A_LSP): **TEST NOT POSSIBLE** — the pre-registered first stage failed: at fixed
distance, |Z| and |sin b|, XP [M/H] RISES with R_gal (+0.013 ± 0.001 dex/kpc for the O-rich K−W4 stars, z +16; +0.002 ± 0.001
for the LSP stars), i.e. with those controls R_gal does not trace the disc's outward metallicity decline in these samples (at
fixed distance it mostly encodes longitude, mixing bulge-direction fields). The reduced forms (K−W4: −0.006 ± 0.001 per kpc;
log A_LSP: −0.017 ± 0.001) are therefore not interpreted. Counted as 2 tests.

## PREREG19.md — cycle 15: metallicities not on the APOGEE system (frozen 7033e8d, 05:09:33 UTC). Bar |z| >= 3.40
Key point fixed in advance: XP [M/H] is trained on APOGEE labels, so all earlier "XP" results share the APOGEE system and its
reported amplitude-dependent bias. Strict GSP-Spec (first 13 flags '0') leaves only 288 stars in total.
| test | metallicity | slope | z | per-survey z | XP slope, same stars | ratio | verdict |
|---|---|---|---|---|---|---|---|
| U1 K−W4 (O-rich) | RVS strict (n 32/43/74) | −0.620 ± 0.190 | −3.3 | −0.6, −2.3, −2.4 | −0.608 ± 0.164 | 1.02 | inconclusive (just below the bar) |
| U2 K−W4 (O-rich) | GALAH survey [Fe/H] (n 888) | −0.091 ± 0.029 | −3.2 | — | −0.437 ± 0.048 | 0.21 | inconclusive |
| U3 log A_puls | RVS strict (n 40/106/62) | −0.830 ± 0.064 | −13.0 | −2.1, −10.9, −6.7 | −0.565 ± 0.060 | 1.47 | SURVIVES |
| U4 log A_LSP | RVS strict (n 0/86/51) | −0.779 ± 0.105 | −7.4 | −, −6.6, −3.7 | −0.417 ± 0.084 | 1.87 | SURVIVES |
EXPLORATORY (not pre-registered; all calibrated GSP-Spec values, no flag cut — known to be less reliable for cool giants):
K−W4 −0.144 ± 0.014 (z −10.2; −2.4, −5.7, −8.3; ratio to XP 0.24); log A_puls −0.103 ± 0.008 (z −12.9; ratio 0.43);
log A_LSP −0.107 ± 0.008 (z −13.2; ratio 0.53).
Reading: on non-APOGEE metallicity scales the dust trend keeps its sign but misses the strict bar (−3.3σ RVS strict with the
same slope as XP on those stars; −3.2σ GALAH with a slope ~5× smaller than XP on the same stars). The full-sample RVS values
(exploratory) give the same sign at 10σ but a slope ~4× smaller than XP. So: the SIGN of "metal-poor O-rich LPVs are dustier"
holds on every scale; its SIZE on the XP/APOGEE scale may be inflated, consistent with the reported amplitude-dependent APOGEE
bias and with the kinematic IV/O = 0.63 [0.37, 0.90]. Per the pre-registered consequence rule the candidate is not
downgraded to "artefact" (U1/U2 are not "NOT SEEN"), but it is **no longer called a discovery**: on independent scales it is
below the strict bar. For the LSP and pulsation amplitudes, strict RVS gives slopes as steep as or steeper than XP (small
samples of hotter, cleaner stars), which does not match the report that the field amplitude trend is ~0 with RVS; the
difference may come from the flag selection.

## PREREG20.md — cycle 16: XP instrumented by Gaia RVS [M/H] (frozen 377c5c0, 05:11:48 UTC). Bar |z| >= 3.41
| outcome | 2SLS slope (RVS instrument) | z | per-survey z | OLS XP slope, same stars | ratio | first-stage F (G/D/A) | verdict |
|---|---|---|---|---|---|---|---|
| V1 K−W4 (O-rich) | −0.687 ± 0.064 | −10.7 | −2.5, −6.9, −9.1 | −0.605 | 1.14 | 533 / 724 / 220 | **SURVIVES (bias-cancelled)** |
| V2 log A_LSP | −0.215 ± 0.022 | −9.8 | −6.4, −7.1, −4.1 | −0.204 | 1.06 | 1692 / 1557 / 78 | **SURVIVES** |
| V3 log A_puls | −0.222 ± 0.028 | −7.9 | −5.1, −6.0, −3.0 | −0.241 | 0.92 | 1763 / 1282 / 41 | **SURVIVES** |
Reading: using Gaia RVS metallicity as an instrument for XP — which removes random noise and any bias that exists only on the
APOGEE system — gives the same slopes as XP alone (ratios 0.9–1.1). The ~4× smaller raw RVS slopes of cycle 15 are therefore
noise dilution in the (unflagged) RVS values, not an inflated XP slope. All three pass the discovery bar (75 tests; every survey
individually significant). Caveat: if Gaia RVS also reads large-amplitude, dusty stars as metal-poor in the same direction,
this test does not remove that shared part. Together with the kinematic test (cycle 10: real gradient, IV/O 0.63 [0.37, 0.90])
the evidence favours a real metallicity dependence, with a possible readout contribution that is not dominant.

## Status after 16 cycles (75 decision tests)
Candidate finding (re-instated after cycle 16): "In Milky Way field O-rich long-period variables, 22-µm dust excess, LSP
amplitude and pulsation amplitude all rise toward lower metallicity at fixed M_K, T_eff, extinction (and, for dust, period,
amplitude and kinematics)." Strongest checks passed: three surveys, out-of-sample, kinematic proxy, RVS-instrumented
metallicity, dust signal absent in the least variable stars. Not excluded: a readout bias shared by APOGEE-system and Gaia RVS
metallicities; Gaia LPV catalogue entry selection (lsp-entry thread); literature checked at abstract level only.

## How cycles 15 and 16 must be read (framing correction, at the coordinator's request)
Cycle 15 (metallicities off the APOGEE system, no model) is the **primary** test of the readout question; it fell just short
of the bar (RVS strict −3.3σ, GALAH −3.2σ, both with the same sign). Cycle 16 was designed AFTER that miss to rescue it; even
though it was pre-registered before computing, choosing a model-dependent method after a failed clean test is a forking path.
Cycle 16 is therefore a **model-dependent supplement**, not a confirmation. Status: **candidate**, not discovery.

## PREREG21.md — cycle 17 (frozen 83eabd8, 05:13:44 UTC). Bar |z| >= 3.42
| test | value | z | verdict |
|---|---|---|---|
| W1 K−W4, XP instrumented by GALAH [Fe/H] (GALAH O-rich, n 888, F 203) | −0.366 ± 0.113 (OLS-XP −0.437) | −3.2 | not shown (same sign, below bar) |
| W2 log A_LSP, GALAH-instrumented (n 849, F 838) | −0.085 ± 0.034 (OLS-XP −0.177) | −2.5 | not shown |
| W3 (XP − RVS_all) on log A_tot, holding RVS_all fixed | −0.448 ± 0.011 dex per dex | −40.7 (−11.7, −26.3, −29.8) | rule: "XP READS LARGE-AMPLITUDE STARS LOWER THAN RVS" |
**Caveat on W3 found after the run (not anticipated in the pre-registration):** RVS_all is noisy, so holding it fixed does not
hold the true metallicity fixed; if true metallicity and amplitude are related, the leftover true metallicity enters XP − RVS
and produces a negative log A_tot coefficient even without any XP bias. W3 therefore cannot separate "XP amplitude bias" from
"real metallicity–amplitude relation + RVS noise". Its verdict is recorded but should not be read as proof of a bias.
Reading: with a third, independent metallicity system (GALAH) the dust slope keeps its sign and roughly its size (−0.37 vs
−0.44) but stays at −3.2σ, below the strict bar. Nothing in cycles 15–17 contradicts the sign; nothing on a non-APOGEE scale
alone reaches the bar.

### Note on Gaia RVS as an "independent" metallicity (added 05:35 UTC after the lsp-gc thread's cycles 13–16)
The globular-cluster thread finds that, inside clusters, Gaia RVS reads LSP stars 0.14 ± 0.06 dex lower than non-LSP stars
(XP: −0.03 ± 0.04). If RVS also reads variable stars low, then (a) cycle 15's RVS tests are not free of an amplitude bias, and
(b) cycle 16's instrument assumption ("the bias is on the APOGEE system only") may fail, in which case the 2SLS slopes keep
the shared bias. Cycles 15–16 therefore do not settle the readout question; only the kinematic test (cycle 10, IV/O 0.63
[0.37, 0.90]) is free of any metallicity readout. The Gaia-only replication of cycle 18 (PREREG22) uses RVS and inherits this
caveat; it tests replication in untouched stars, not freedom from readout bias.

## PREREG23.md — cycle 19 (frozen 88a8d61, 05:42:34 UTC; the "~05:55" in the file header is a typo, the commit time is binding). Bar |z| >= 3.43
Metallicity: Gaia DR4 GSP-Spec **ANN** [M/H] (mh_gspspec_ann), which the lsp-gc thread found NOT to read LSP stars low inside
globular clusters (−0.003 ± 0.043). Not APOGEE-trained, no correction, all finite values (no strict-flag stars exist for ANN).
| test | ANN slope (combined) | z | per survey (coef ± se, z) | XP same stars | ANN/XP | verdict |
|---|---|---|---|---|---|---|
| Y1 K−W4 (O-rich) | −0.128 ± 0.037 | −3.43 (just above −3.434) | GALAH −0.177±0.077 (−2.3), DR19 −0.214±0.065 (−3.3), APOGEE −0.037±0.056 (−0.7) | about −0.6 | 0.2 | inconclusive (misses the bar by <0.01σ; 2 surveys p<0.05) |
| Y2 log A_LSP | −0.039 ± 0.013 | −3.0 | GALAH −0.092 (−4.1), DR19 −0.085 (−3.6), APOGEE **+0.067 (+2.8)** | −0.205 | 0.19 | inconclusive |
| Y3 log A_puls | +0.030 ± 0.016 | +1.9 | GALAH −0.069 (−2.4), DR19 −0.021 (−0.7), APOGEE **+0.139 (+5.5)** | −0.247 | −0.12 | inconclusive |
Descriptive, stars with ANN interval < 0.2 dex: essentially identical (Y1 −0.111 ± 0.038, z −2.9).
Exploratory (computed after the tests, not pre-registered): ANN tracks XP well (O-rich dust samples: correlation 0.88 GALAH,
0.76 DR19, 0.68 APOGEE; slope of XP on ANN 0.88, 0.71, 0.53). So the small ANN slope is NOT just ANN noise: even dividing by
these first-stage slopes, the implied XP-scale dust slope is about −0.2 to −0.3, i.e. roughly one third to one half of the XP
OLS slope (−0.6), and far below the cycle-16 MatisseGauguin-instrumented value. The likely reading: cycle 16's agreement with
XP was produced by the MatisseGauguin LSP-low bias that lsp-gc found, and a large part of the XP dust trend is a readout bias.

Reading of cycle 19:
- **Dust:** a residual trend of the same sign remains on ANN (GALAH and DR19 both negative at p<0.05), but it is about one
  fifth of the XP slope and falls a hair short of the bar. Status changes from "candidate" to **"weak candidate, mostly
  readout"**: the strong cycle 1–13 dust trend is largely not confirmed by a metallicity without known LSP bias.
- **Pulsation amplitude:** "metal-poor stars pulsate more strongly" (PREREG1 P2 and later) is **not supported** on ANN;
  the APOGEE sample even shows the opposite sign (+5.5σ). This trend is now best read as APOGEE-system/MatisseGauguin readout.
- **LSP amplitude:** GALAH and DR19 keep a negative ANN slope (−4.1σ, −3.6σ) but APOGEE is positive (+2.8σ); combined −3.0σ.
- The APOGEE sample behaving differently on ANN is unexplained (different selection; RVS coverage of brighter APOGEE stars).
Only the kinematic test (cycle 10) remains free of any metallicity readout; its IV/O 0.63 was computed with XP as O and
should be redone with ANN as O (next step, not done).

## PREREG24.md — cycle 20: kinematic test on the ANN scale (frozen cde4a78, 05:45:23 UTC). Bar |z| >= 3.44
O-rich stars with ANN [M/H] and kinematics: n 871 / 1,953 / 2,002 (GALAH / DR19 / APOGEE); ANN first stage on V_pec t = −11.9,
−10.8, −6.6 (all used).
| test | value | z | per survey z | verdict |
|---|---|---|---|---|
| Z1 K−W4 on V_pec (reduced form, no metallicity) | +0.0381 ± 0.0077 per 100 km/s | +4.97 | GALAH +3.7, DR19 −0.3, APOGEE +5.2 | **REAL** |
| Z2 IV_ANN − O_ANN (bootstrap 300) | −0.193 ± 0.102 | −1.88 | GALAH −2.3, DR19 +1.5, APOGEE −3.5 | CONSISTENT (by the |z|<2 rule; z is −1.9) |
Descriptive: IV on the ANN scale −0.48 (per survey −0.48, +0.05, −1.33) vs ANN OLS −0.13; IV on the XP scale −0.37 vs XP OLS
−0.58. Exploratory (not pre-registered): K−W4 on V_pec holding ANN [M/H] fixed: +0.043 ± 0.009 (≈5σ), i.e. the kinematic
dust gradient is not removed by ANN metallicity.
Reading: the readout-free fact stands — **dustier O-rich LPVs are kinematically hotter** (older / thick-disk-like population)
at fixed luminosity, temperature, extinction, distance and latitude, in GALAH and APOGEE stars (not in DR19). How much of
that is metallicity is unsettled: ANN metallicity alone explains only about a quarter to a third of it (−0.13 vs −0.48), and
the difference is not significant (−1.9σ) because the bootstrap error is large. Either age/mass along with kinematics drives
dust, or ANN slopes are attenuated; this test cannot separate them. Status of "low metallicity → more dust": **weak candidate**.
Status of "kinematically hot O-rich LPVs are dustier": robust in 2 of 3 surveys (+4.97σ), cause open.

## PREREG22.md — cycle 18: untouched Gaia-only O-rich LPVs, RVS MatisseGauguin strict [M/H] (frozen 2335a6f, 05:15:07 UTC). Bar |z| >= 3.43
Sample: Gaia DR4 LPV score ≥ 3, Gaia O-rich, strict RVS [M/H], ϖ/σ > 5, |b| > 5°, none of the 7,176 previously used stars,
M_Ks < −4.5: 5,179 stars (2MASS/AllWISE fetched by async upload in chunks, code/fetch_gaiaonly2.py, because the planned sync
upload timed out; the joins and columns are as pre-registered).
| test | slope | z | half l<180 | half l≥180 | verdict |
|---|---|---|---|---|---|
| X1 K−W4 | −0.145 ± 0.036 (n 4,322) | −4.0 | −0.215 ± 0.060 (−3.5) | −0.078 ± 0.039 (−2.0) | REPLICATED IN AN UNTOUCHED SAMPLE |
| X2 log A_LSP | −0.282 ± 0.026 (n 3,120) | −10.7 | −8.7 | −6.6 | REPLICATED |
| X3 log A_puls | −0.194 ± 0.020 (n 4,250) | −9.5 | −7.5 | −6.2 | REPLICATED |
**Caveat that controls the reading:** this pre-registration was written before lsp-gc showed that the MatisseGauguin RVS
values read LSP stars low inside clusters; ANN (cycle 19) does not, and on ANN the pulsation-amplitude trend vanishes in the
survey samples. So cycle 18 shows that the RVS-MG trends replicate in untouched stars, i.e. they are not a sample-selection
accident; it does NOT show they are free of the MG readout bias. The dust slope here (−0.145) is close to the ANN slope in the
survey samples (−0.128), much smaller than the XP slope (−0.6).

## PREREG25.md — cycle 21: the untouched Gaia-only sample on ANN [M/H] (frozen 53dde32, 05:51:46 UTC). Bar |z| >= 3.45
5,179 stars, all with ANN (code/fetch_ann_gaiaonly.py, a25_test.py; A_tot = max(A_LSP, A_puls) as in o12_test.py, a detail
the pre-registration did not spell out). Correlation MG–ANN 0.68.
| test | ANN slope | z | half l<180 | half l≥180 | MG, same stars | verdict |
|---|---|---|---|---|---|---|
| A1 K−W4 | −0.169 ± 0.055 (n 4,322) | −3.1 | −2.7 | −1.5 | −0.090 ± 0.032 (−2.8) | inconclusive |
| A2 log A_LSP | −0.454 ± 0.036 (n 3,120) | −12.6 | −9.9 | −8.1 | (−0.282, cycle 18) | **REPLICATED ON ANN** |
| A3 log A_puls | −0.198 ± 0.036 (n 4,250) | −5.5 | −3.0 | −4.8 | −0.194 ± 0.020 (−9.5) | **REPLICATED ON ANN** |
| A4 (MG − ANN) on log A_tot | −0.147 ± 0.013 dex per dex | −11.0 | −9.2 | −6.4 | | MG READS LARGE-AMPLITUDE STARS LOW (evidence, see caveat) |
Reading:
- **LSP amplitude:** in stars never used before, with a metallicity that does not misread LSP stars in clusters, metal-poor
  O-rich giants have much larger LSP amplitudes (−12.6σ, both halves of the sky). Together with GALAH (−4.1σ) and DR19
  (−3.6σ) on ANN this is the paper's main result surviving the readout objection. The APOGEE sample on ANN (+2.8σ) disagrees
  and is unexplained. This is a confirmation of the paper, not a new discovery.
- **Pulsation amplitude:** negative on ANN here (−5.5σ) but not in the survey samples (cycle 19: GALAH −2.4, DR19 −0.7,
  APOGEE +5.5). Mixed; not settled.
- **Dust:** same sign again (−3.1σ), again below the bar. Across all bias-free metallicities (cycles 15, 17, 19, 21) the dust
  slope is always negative, roughly −0.1 to −0.2 mag per dex, and never passes the bar alone. Status: weak candidate.
- **A4:** MatisseGauguin reads larger-amplitude stars about 0.15 dex lower per dex of amplitude than ANN, consistent with the
  lsp-gc cluster finding; subject to the cycle-17 W3 caveat (pipeline noise differences can mimic it).

## PREREG26.md — cycle 22: APOGEE sign flip on ANN (frozen 1d9e938, 05:55:53 UTC). Bar |z| >= 3.46
Cut S (|b| > 5°, ϖ/σ > 5): 1,768 APOGEE stars in S, 740 not.
| test | value | z | verdict |
|---|---|---|---|
| B1 log A_LSP on ANN, APOGEE in S | +0.076 ± 0.027 (n 1,152) | +2.8 | **FLIP PERSISTS** |
| B2 log A_puls on ANN, APOGEE in S | +0.165 ± 0.028 (n 1,371) | +5.9 | **FLIP PERSISTS** |
| B3 ANN × not-S interaction, log A_LSP | +0.100 ± 0.059 | +1.7 | not shown |
Descriptive: not-S stars +0.155 (+2.6) and +0.250 (+4.1); GALAH and DR19 with ϖ/σ > 5 unchanged (−4.1σ, −3.6σ for log A_LSP).
Reading: **the hypothesis failed** — the APOGEE positive sign is not caused by low-latitude or poor-parallax stars. The flip
is a property of the APOGEE main-sample stars themselves and remains unexplained. Candidate explanations for later (not
tested): ANN's temperature sensitivity for the coolest, most luminous APOGEE giants (the amplitude fits have no T_eff term);
how the APOGEE target selection (2MASS colour/magnitude) picks LPVs; RVS S/N. Until it is explained, "metal-poor → larger
LSP amplitude on ANN" holds in 3 of 4 samples (GALAH, DR19, Gaia-only), not all.

## PREREG27.md — cycle 23: ANN temperature control (frozen e9b3f6f, 05:56:45 UTC). Bar |z| >= 3.46
[M/H] slope with T_ANN (per 1000 K) in the model:
| sample | log A_LSP on ANN [M/H] | T_ANN coef | log A_puls on ANN [M/H] | T_ANN coef |
|---|---|---|---|---|
| APOGEE (tests C1, C2) | +0.018 ± 0.030 (+0.6) | −0.165 (−3.5) | +0.113 ± 0.029 (+3.9) | −0.086 (−2.4) |
| GALAH (descriptive) | −0.379 ± 0.038 (−9.9) | −1.02 (−10.4) | −0.219 ± 0.042 (−5.2) | −0.55 (−5.4) |
| DR19 (descriptive) | −0.294 ± 0.042 (−7.0) | −0.77 (−8.3) | −0.169 ± 0.041 (−4.2) | −0.52 (−6.0) |
Verdicts: C1 **unclear** (the APOGEE LSP flip goes away, slope ≈ 0); C2 **FLIP PERSISTS** (+3.9σ).
Descriptive but large: in GALAH and DR19 the ANN [M/H] slope of log A_LSP becomes 4× steeper once ANN T_eff is held fixed
(−0.092 → −0.379; −0.085 → −0.294). ANN [M/H] and T_eff come from the same spectrum fit and are correlated; part of this could
be correlated pipeline errors rather than physics. Not a test; to be checked in independent stars (cycle 24, pre-registered).

## PREREG28.md — cycle 24: ANN temperature control in the untouched Gaia-only sample (frozen c7e07e1, 05:57:22 UTC). Bar |z| >= 3.47
| test | [M/H] slope with T_ANN | z | T_ANN coef | verdict |
|---|---|---|---|---|
| D1 log A_LSP | −0.477 ± 0.037 (n 3,120) | −12.8 | −0.97 (−8.3) | not steeper (vs −0.454 without T: difference −0.4σ) |
| D2 log A_puls | −0.210 ± 0.038 (n 4,250) | −5.6 | −0.84 (−10.8) | **NEGATIVE** |
Reading: in untouched stars the temperature term changes nothing (the slope was already steep), so the cycle-23 steepening in
GALAH/DR19 is not a general "temperature unmasks the effect" law; rather, with T_ANN held fixed, three samples land at similar
slopes (GALAH −0.38, DR19 −0.29, Gaia-only −0.48 dex of LSP amplitude per dex of [M/H]) and APOGEE at ≈ 0. Summary across
cycles 19–24 on ANN: **"metal-poor O-rich giants have larger LSP amplitudes" holds in 3 of 4 independent samples, strongly in
untouched stars (−12.6 to −12.8σ, both sky halves), and is not a metallicity readout artefact there; the APOGEE main sample
is the exception and is unexplained (not latitude/parallax, LSP part partly temperature).** Pulsation amplitude is negative on
ANN in the Gaia-only stars (−5.6σ with T, −5.5σ without), and in GALAH/DR19 once T is held fixed; APOGEE again positive.

## PREREG29.md — cycle 25: ASPCAP quality cuts as a selection effect (frozen 4d03681, 05:58:55 UTC). Bar |z| >= 3.48
APOGEE-style cuts applied to DR19 keep 2,771 of 2,937 stars.
| test | value | z | verdict |
|---|---|---|---|
| F1 log A_puls on ANN (+T_ANN), DR19 kept | −0.226 ± 0.045 (n 2,185) | −5.0 | **NO FLIP** |
| F2 ANN × kept interaction | −0.179 ± 0.092 | −1.9 | not shown (wrong sign for the hypothesis) |
Descriptive: dropped stars +0.263 ± 0.084 (n 143); log A_LSP kept −0.357 (−7.5σ), dropped +0.088 (n 94).
Reading: **hypothesis rejected** — the ASPCAP cuts remove few DR19 stars and do not make the slope positive. (The small
dropped group leans positive, which is suggestive but too small to explain the APOGEE sample.) The APOGEE flip remains
unexplained after three explanations (latitude/parallax, temperature, ASPCAP-cut selection).

## PREREG30.md — cycle 26: APOGEE bright/faint split (frozen e2141cf, 05:59:43 UTC). Bar |z| >= 3.48
Median G = 12.51 among APOGEE stars in the log A_puls fit (ANN + T_ANN model).
| fit | ANN slope | z |
|---|---|---|
| log A_puls, faint half (G > 12.51) — G1 | +0.194 ± 0.039 (n 981) | +5.0 |
| log A_puls, bright half | −0.014 ± 0.061 (n 981) | −0.2 |
| G2 interaction ANN × bright | −0.101 ± 0.053 | −1.9 |
| log A_LSP faint half (descriptive) | +0.181 ± 0.039 (n 821) | +4.7 |
| log A_LSP bright half (descriptive) | −0.297 ± 0.065 (n 798) | −4.6 |
Verdicts: G1 "unclear", G2 "not shown" — **the hypothesis (flip in the bright half) is wrong; the opposite holds**: the APOGEE
flip lives in the FAINT half, while bright APOGEE stars behave like the other samples (LSP −0.30, −4.6σ). Faint (G > 12.5)
APOGEE giants with H < 12.2 are very red: heavily reddened or dusty, distant (bulge/inner disk); their RVS spectra have low
S/N. A plausible but untested reading: ANN [M/H] at low RVS S/N for very red giants is unreliable in a way that tracks
amplitude. Next test (cycle 27): RVS S/N threshold in all samples.

## PREREG31.md — cycle 27: RVS spectrum S/N halves in all four samples (frozen bc95140, 06:00:26 UTC). Bar |z| >= 3.49
rvs_spec_sig_to_noise fetched for 12,066 stars (code/fetch_rvssnr.py). Model log A ~ bins + ANN [M/H] + T_ANN, per-sample
median split on RVS S/N.
| sample (median S/N) | log A_LSP high S/N | low S/N | log A_puls high S/N | low S/N |
|---|---|---|---|---|
| GALAH (112/122) | −0.491 ± 0.054 (−9.1) | −0.216 (−4.2) | −0.349 (−5.4) | −0.051 (−0.9) |
| DR19 (75) | −0.389 ± 0.066 (−5.9) | −0.238 (−4.3) | −0.195 (−2.9) | −0.139 (−2.9) |
| APOGEE (69/70) | −0.326 ± 0.062 (−5.2) | **+0.165 (+4.6)** | −0.038 (−0.6) | **+0.158 (+4.5)** |
| Gaia-only untouched (115/116) | −0.448 ± 0.059 (−7.6) | −0.550 (−13.2) | −0.130 (−2.0) | −0.339 (−8.7) |
Verdicts: **H1 "FLIP GONE AT HIGH S/N"** (APOGEE positive sign only in the low-S/N half); **H2 "LSP TREND ON HIGH-S/N ANN"**:
combined −0.421 ± 0.030 dex per dex, **z = −14.1**, all four samples negative at p < 0.05 (−9.1, −5.9, −5.2, −7.6).
Reading:
- The APOGEE exception is explained by low-S/N RVS spectra (ANN unreliable there, in a way that tracks amplitude). Honest
  note: this explanation was the fifth one tried for the APOGEE flip (cycles 22, 23, 25, 26, 27) and cycle 26's result
  pointed to it; every attempt was pre-registered and counted in the Bonferroni bar.
- **On high-quality RVS ANN metallicities — not trained on APOGEE and shown by lsp-gc not to misread LSP stars in globular
  clusters — metal-poor O-rich giants have larger LSP amplitudes in all four independent samples (one never used before),
  z = −14.1, far above the cumulative bar.** This meets the project's discovery rule (corrected bar + p < 0.05 same sign in
  ≥ 2 independent surveys). What it establishes is that the paper's main result is NOT a metallicity-readout artefact — the
  strongest objection raised against it. It is a confirmation, not a new phenomenon.
- Pulsation amplitude on high-S/N ANN: negative in GALAH (−5.4σ), DR19 (−2.9σ), Gaia-only (−2.0σ), ~0 in APOGEE; mixed.
- Dust: unchanged, weak candidate.

## PREREG32.md — cycle 28: dust and pulsation amplitude on high-S/N ANN (frozen 5f973b0, 06:04:08 UTC). Bar |z| >= 3.50 (as written; exact 3.49)
| sample | K−W4 high S/N | low S/N | log A_puls high S/N | low S/N |
|---|---|---|---|---|
| GALAH | −0.108 ± 0.056 (−1.9) | −0.181 (−2.0) | −0.349 (−5.4) | −0.051 (−0.9) |
| DR19 | −0.130 ± 0.084 (−1.5) | −0.200 (−2.3) | −0.195 (−2.9) | −0.139 (−2.9) |
| APOGEE | **+0.236 ± 0.071 (+3.3)** | +0.337 (+5.2) | −0.038 (−0.6) | +0.158 (+4.5) |
| Gaia-only | −0.134 ± 0.083 (−1.6) | −0.270 (−3.9) | −0.130 (−2.0) | −0.339 (−8.7) |
I1 dust, high-S/N combined: **−0.031 ± 0.035, z −0.88 → "NOT SEEN"** (no sample negative at p < 0.05).
I2 pulsation, high-S/N combined: −0.173 ± 0.032, z −5.4, 3 samples negative (not blind; no discovery use).
Reading: **the dust–metallicity candidate is not supported** on the cleanest metallicity: on high-S/N ANN with ANN T_eff held
fixed the combined slope is zero, and APOGEE is even positive. (Caveat: with T_ANN rather than the XP/photometric T_eff used in
cycles 1–19, the dust model changed; T_ANN and ANN [M/H] are fitted together.) Final status of the dust idea: **not
supported; the strong XP-based trend was mostly the APOGEE-system amplitude readout bias.** The robust, readout-free fact that
dusty O-rich LPVs are kinematically hotter (cycle 20) remains, cause open. Pulsation amplitude: negative on high-S/N ANN
(−5.4σ, not blind), likely real but weaker than on XP.

## PREREG33.md — cycle 29: age and the kinematic dust gradient, APOGEE (frozen 157e655, 06:05:29 UTC). Bar |z| >= 3.50
n = 2,002 O-rich APOGEE stars with kinematics and astroNN age.
| fit | coefficient | z |
|---|---|---|
| J1 K−W4 on age (Gyr) + controls | +0.0062 ± 0.0053 | +1.2 → not shown |
| K−W4 on V_pec, without age | +0.0701 ± 0.0135 | +5.2 |
| K−W4 on V_pec, with age (J2) | +0.0694 ± 0.0138 | +5.0 → **NOT EXPLAINED BY AGE** |
| age on V_pec (descriptive) | +0.168 ± 0.064 Gyr per 100 km/s | +2.6 |
Reading: astroNN age does not explain the kinematic dust gradient (caveat: astroNN ages of luminous LPVs are extrapolations
and only weakly track V_pec here). With high-S/N ANN [M/H] showing no dust trend (cycle 28), the gradient is explained by
neither metallicity nor age so far. Open puzzle.

## PREREG34.md — cycle 30: kinematic dust gradient in the untouched Gaia-only sample (frozen 0e4c17c, 06:06:26 UTC). Bar |z| >= 3.50 (exact 3.501)
DR3 kinematics for 5,454 of the stars (5,402 with RV; code/fetch_kin_gaiaonly.py); n = 4,259 in K1.
| fit | V_pec coefficient (per 100 km/s) | z | verdict |
|---|---|---|---|
| K1 K−W4 ~ V_pec + T_ANN + log d + |sin b| | +0.0689 ± 0.0135 | +5.1 | **REPLICATED IN UNTOUCHED STARS** |
| high-S/N half, without ANN | +0.0920 ± 0.0268 | +3.4 | |
| K2 high-S/N half, with ANN [M/H] | +0.0841 ± 0.0281 | +2.99 | "partly" (misses the 3.0 line by 0.01) |
| ANN [M/H] coefficient in K2 | −0.085 ± 0.094 | −0.9 | |
Reading: **dustier O-rich LPVs are kinematically hotter** — now in three independent samples (GALAH +3.7σ, APOGEE +5.2σ,
untouched Gaia-only +5.1σ; DR19 −0.3σ), each fit at fixed M_Ks, temperature, distance and latitude. Adding a clean (high-S/N
ANN) metallicity barely changes it (0.092 → 0.084) and the metallicity term itself is ~0; astroNN age did not explain it in
APOGEE (cycle 29). By the project's rule (cumulative bar and p < 0.05 in >= 2 independent samples) this relation qualifies,
but it was found in cycle 10 as a by-product, and its cause is open. Candidate physics (not tested): at fixed luminosity,
kinematically older stars have lower mass, i.e. higher L/M, which drives stronger pulsation-driven mass loss; astroNN ages
for luminous LPVs may be too poor to see this. Not yet checked: period control and literature on AGB dust vs kinematics.

### Literature note for cycle 30 (abstract level only, 06:11 UTC)
A search found the technetium (Tc) Mira papers ("Period–mass-loss rate relation of Miras with and without technetium";
"Interplay between pulsation, mass loss, and third dredge-up: More about Miras with and without technetium"; "The impact of
third dredge-up on the mass loss of Mira variables"): Miras without Tc (no third dredge-up, i.e. lower initial mass) and with
Tc form different K−[22] (dust) sequences versus period. A kinematic (older, lower-mass) population being dustier at fixed
luminosity is in the same direction as a mass effect of that kind. So the cycle-30 relation is plausibly the Galaxy-wide,
metallicity-readout-free counterpart of a mass/dredge-up effect, not a wholly new phenomenon. Not checked: full texts, and
whether the cited direction exactly matches ours.

## PREREG35.md — cycle 31: kinematic dust gradient at fixed pulsation period (frozen 97f44e3, 06:09:54 UTC). Bar |z| >= 3.51
| sample | V_pec coef with log P_puls | without (same stars) | log P_puls coef |
|---|---|---|---|
| GALAH | +0.0409 ± 0.0155 (+2.6, n 701) | +0.046 (+2.9) | +0.48 (+4.9) |
| DR19 | −0.0024 ± 0.0152 (−0.2, n 1,568) | +0.000 | +0.31 (+4.8) |
| APOGEE | +0.0637 ± 0.0156 (+4.1, n 1,597) | +0.079 (+4.8) | +0.52 (+6.8) |
| Gaia-only | +0.0565 ± 0.0123 (+4.6, n 3,501) | +0.061 (+4.7) | +0.39 (+6.4) |
L1 combined **+0.0414 ± 0.0072, z = +5.74**, 3 samples positive at p < 0.05 → **SURVIVES AT FIXED PERIOD**.
Reading: holding the pulsation period fixed removes only ~10–20% of the kinematic dust gradient. **Final new result of this
session: at fixed luminosity, temperature, distance, latitude and pulsation period, kinematically hotter (older-population)
O-rich long-period variables carry more 22-µm dust excess; it is seen in three independent samples (one never used before,
+4.6σ), is not explained by a readout-free metallicity (high-S/N ANN) or by astroNN age, and is absent in the DR19 sample
(unexplained).** Direction is consistent with a lower-mass (no third dredge-up) population being dustier at fixed period
(Tc-poor vs Tc-rich Miras, abstract level). Not checked: full literature, whether V_pec is tracing mass or something else
(e.g. a bulge/thick-disc mix of different initial composition), DR19's null.

## PREREG36.md — cycle 32: Galactocentric annulus 6 < R < 11 kpc (frozen 2b4c16d, 06:11:48 UTC). Bar |z| >= 3.51
| sample | V_pec coef in annulus (period incl.) | R ≤ 6 kpc (descriptive) | n inner / annulus / outer |
|---|---|---|---|
| GALAH | +0.028 ± 0.032 (+0.9) | +0.041 (+2.5) | 341 / 312 / 48 |
| DR19 | +0.034 ± 0.035 (+1.0) | −0.013 (−0.6) | 505 / 461 / 602 |
| APOGEE | +0.075 ± 0.032 (+2.3) | +0.000 (0.0) | 370 / 590 / 637 |
| Gaia-only | +0.059 ± 0.021 (+2.9) | +0.069 (+3.5) | 1,282 / 2,057 / 162 |
N1 combined **+0.0522 ± 0.0140, z = +3.73**, 2 samples positive at p < 0.05 → **SURVIVES OUTSIDE THE INNER GALAXY**.
Reading: the gradient is present among disc stars in the solar annulus (with DR19 now also positive there, +1.0σ), so it is
not only a bulge/inner-Galaxy mixture. Slopes in the annulus (0.03–0.075) are similar to the full samples.

### IMPORTANT CORRECTION NOTE (06:14 UTC, from lsp-gc round 30–31 via the coordinator)
With flag-clean ANN values (F1: no digit 2 or 3 in flags_gspspec_ann) ANN ALSO reads LSP stars ~0.09 ± 0.03 dex low inside
globular clusters; the earlier "no offset" (−0.003) was an average of clean fits (−0.09) and failed fits (+0.23, hot ANN
temperatures). Cycles 19–32 used ANN WITHOUT a flag cut as "a metallicity with no known LSP reading bias"; that premise is
now broken. Consequences:
- Cycles 19, 21, 23–28 (ANN slopes): the label "free of readout bias" is withdrawn. A constant LSP-star offset does not by
  itself change slopes among LSP stars, but an offset that grows with amplitude would; this is not known for ANN.
- Cycle 27's "main result confirmed in all four samples, z −14.1" is downgraded to "confirmed on ANN, which may share an
  RVS readout bias"; it is no longer evidence against the readout objection.
- The ANN no-flag sample includes failed fits (hot T_ANN); cycles 19–28 numbers mix good and failed fits.
- NOT affected: cycles 20, 29–32 reduced forms (K−W4 vs kinematics), which use no metallicity; cycle 30 K2 and the
  "metallicity does not explain it" statements used ANN as a control and are re-checked with F1 below.
- Dust "not seen" on ANN (cycle 28): a low reading of large-amplitude/dusty stars would push the slope NEGATIVE, so a null
  on ANN still argues against a dust–metallicity trend, but the ANN mixture of failed fits weakens it.

## PREREG37.md — cycle 33: main results with flag-clean ANN F1 (frozen 370e03a, 06:13:24 UTC). Bar |z| >= 3.52
F1 stars: GALAH 1,220, DR19 2,878, APOGEE 2,411, Gaia-only 5,170 (most stars are F1 in these cool-giant samples).
| test | per sample | combined | verdict |
|---|---|---|---|
| P1 log A_LSP on ANN (high S/N, +T_ANN) | GALAH −0.520 (−8.3), DR19 −0.395 (−5.4), APOGEE −0.379 (−5.1), Gaia-only −0.449 (−7.6) | −0.444 ± 0.033, z −13.4 | STILL NEGATIVE ON F1 |
| P2 K−W4 on ANN (high S/N) | −0.101 (−1.8), −0.114 (−1.3), **+0.282 (+3.7)**, −0.133 (−1.6) | −0.023 ± 0.036, z −0.6 | NOT SEEN |
| P3 V_pec with period AND F1 ANN control | +0.037 (+2.1), +0.012 (+0.7), +0.077 (+4.7), +0.051 (+4.1) | +0.0465 ± 0.0078, z +5.95 | KINEMATIC GRADIENT NOT EXPLAINED BY F1 METALLICITY |
Reading: restricting to clean ANN fits changes none of the numbers materially. But since flag-clean ANN reads LSP stars low
in clusters (lsp-gc), P1 shows only that the amplitude slope among LSP stars is robust on clean RVS fits; whether RVS also
reads LARGER-amplitude LSP stars lower (which would fake part of P1) is untested. Status after the correction:
- Paper's main result vs readout objection: **not settled** by RVS (ANN or MG). Cycle 27/33 slopes are consistent with it,
  not proof.
- Dust–metallicity: not supported (null on ANN in both flag versions; APOGEE positive).
- **Kinematic dust gradient: unaffected by the correction** (uses no metallicity; survives F1-metallicity control, +5.95σ,
  3 samples).

## PREREG38.md — cycle 34: metallicity-free check in the untouched Gaia-only stars (frozen a10ea50, 06:16:44 UTC). Bar |z| >= 3.52
| test | V_pec coefficient (per 100 km/s) | z | verdict |
|---|---|---|---|
| Q1 log A_LSP | +0.0919 ± 0.0090 (n 3,063) | +10.2 | **REPLICATED (METALLICITY-FREE)** |
| Q2 log(A_LSP/A_puls), dilution-immune | +0.0159 ± 0.0097 (n 2,141) | +1.6 | inconclusive (as in cycle 7, +2.7) |
Reading: without any metallicity, kinematically hotter (older, on average more metal-poor) O-rich giants have larger LSP
amplitudes, in stars never used before — the same direction as the paper's metallicity result and immune to any
spectroscopic readout bias. It cannot separate metallicity from age/mass, and the blending-immune ratio test is not
significant, so part of it could be light dilution in crowded fields (log d and |sin b| are controlled). This is the
strongest readout-free support available here for the paper's population effect.

## PREREG39.md — cycle 35: parallax precision (frozen 75e3fbc, 06:17:34 UTC). Bar |z| >= 3.52
Stars with ϖ/σ > 10, log(ϖ/σ) controlled, period included: GALAH +0.035 ± 0.023 (+1.5, n 427), DR19 +0.023 ± 0.029 (+0.8,
n 496), APOGEE +0.044 ± 0.015 (+2.9, n 1,216), Gaia-only +0.068 ± 0.013 (+5.1, n 3,300).
R1 combined **+0.0515 ± 0.0088, z +5.83**, 2 samples positive at p < 0.05 → **NOT A PARALLAX-ERROR EFFECT**.
All four samples now have the same sign (DR19 included).


## 番号の対応表と訂正(06:22 UTC、版4スレッドの指摘を受けて)
「N周目」と事前登録ファイルの番号は一致しない(周目 = PREREG番号 − 4、8周目以降)。版4スレッドが指摘した「34周目」の食い違いは
この番号のずれによるもの: **34周目 = PREREG38.md**(code/n38_test.py、results/results_n38.json)で、検定した量は
Q1 **log10 A_LSP** を V_pec に回帰(+0.0919 ± 0.0090、+10.2σ、n 3,063)と Q2 **log10(A_LSP/A_puls)**(+0.0159 ± 0.0097、+1.6σ)。
一方 **PREREG34.md は30周目**で、検定した量は **K−W4(ちり)** と V_pec(+0.0689 ± 0.0135、+5.1σ)。報告の内容と数値は
それぞれのファイル・コード・結果と一致している。今後の報告では検定した量の名前とPREREG番号を必ず書く。
全39件の事前登録ファイルのSHA256は FREEZE_MANIFEST.md に一覧(凍結コミット内の同じファイルと全件一致)。

| 周目 (cycle) | 事前登録ファイル | 検定した量 |
|---|---|---|
| 1 | PREREG4.md | RESULTS.md の該当節 |
| 2 | PREREG5.md | RESULTS.md の該当節 |
| 3 | PREREG6.md | RESULTS.md の該当節 |
| 4 | PREREG7.md | RESULTS.md の該当節 |
| 5 | PREREG8.md | RESULTS.md の該当節 |
| 6 | PREREG9.md | RESULTS.md の該当節 |
| 7 | PREREG10 + PREREG11.md | RESULTS.md の該当節 |
| 8 | PREREG12.md | RESULTS.md の該当節 |
| 9 | PREREG13.md | RESULTS.md の該当節 |
| 10 | PREREG14.md | RESULTS.md の該当節 |
| 11 | PREREG15.md | RESULTS.md の該当節 |
| 12 | PREREG16.md | RESULTS.md の該当節 |
| 13 | PREREG17.md | RESULTS.md の該当節 |
| 14 | PREREG18.md | RESULTS.md の該当節 |
| 15 | PREREG19.md | RESULTS.md の該当節 |
| 16 | PREREG20.md | RESULTS.md の該当節 |
| 17 | PREREG21.md | RESULTS.md の該当節 |
| 18 | PREREG22.md | MG RVS で K−W4・log A_LSP・log A_puls(未使用Gaiaだけ) |
| 19 | PREREG23.md | ANN で K−W4・log A_LSP・log A_puls |
| 20 | PREREG24.md | K−W4 と V_pec(ANN換算) |
| 21 | PREREG25.md | ANN で K−W4・log A_LSP・log A_puls・MG−ANN(未使用Gaiaだけ) |
| 22 | PREREG26.md | APOGEE、銀河面・視差 |
| 23 | PREREG27.md | ANN温度を固定 |
| 24 | PREREG28.md | ANN温度を固定(未使用Gaiaだけ) |
| 25 | PREREG29.md | ASPCAPカットの選択 |
| 26 | PREREG30.md | APOGEEの明るさ |
| 27 | PREREG31.md | RVSのS/Nで二分、log A_LSP |
| 28 | PREREG32.md | RVSのS/Nで二分、K−W4・log A_puls |
| 29 | PREREG33.md | K−W4 と V_pec に年齢 |
| 30 | PREREG34.md | K−W4(ちり)と V_pec、未使用Gaiaだけ |
| 31 | PREREG35.md | K−W4 と V_pec、周期をそろえて |
| 32 | PREREG36.md | K−W4 と V_pec、6<R<11 kpc |
| 33 | PREREG37.md | ANN F1 で log A_LSP、K−W4、K−W4 と V_pec |
| 34 | PREREG38.md | log A_LSP と V_pec、log(A_LSP/A_puls) と V_pec(未使用Gaiaだけ) |
| 35 | PREREG39.md | K−W4 と V_pec、ϖ/σ>10 |

## PREREG40.md — cycle 36: LSP share vs kinematics, untouched Gaia-only (frozen db9dc6a, 06:19:34 UTC; sha256 in manifest). Bar |z| >= 3.52
n = 5,088 (60% have an LSP component, 41% LSP-dominant).
| test (quantity) | V_pec coefficient (per 100 km/s) | z | verdict |
|---|---|---|---|
| S1 LSP presence (finite A_LSP, 0/1) | −0.013 ± 0.013 | −1.0 | inconclusive |
| S2 LSP dominance (A_LSP > A_puls, 0/1) | +0.005 ± 0.013 | +0.4 | NO CHANGE |
Reading: kinematically hot stars do NOT show LSPs more often; what changes with kinematics is the LSP AMPLITUDE among stars
that have one (cycle 34, log10 A_LSP +10.2σ), together with dust (K−W4, cycles 30–35).

## PREREG41.md — cycle 37: blending check for cycle 34 (frozen b7bfdc4, 06:20:46 UTC; sha256 in freeze file). Bar |z| >= 3.52
Quantity: log10 A_LSP on V_pec, stars with ipd_frac_multi_peak = 0 (1,478 of 3,063), with log10(phot_bp_rp_excess_factor)
as a control: **+0.0956 ± 0.0119 per 100 km/s, z +8.0 → NOT BLENDING** (excess-factor coefficient −0.51 ± 0.86).
Reading: the LSP-amplitude–kinematics relation is as strong among stars with no sign of a second image (same slope as all
stars, +0.092), so blended light does not explain it.

## PREREG42.md — cycle 38: parallax errors and log10 A_LSP vs V_pec (frozen 28217d1, 06:22:52 UTC; sha256 in freeze file). Bar |z| >= 3.53
Quantity: log10 A_LSP on V_pec, Gaia-only stars with ϖ/σ > 10 (n 2,827), log(ϖ/σ) controlled: **+0.1008 ± 0.0104, z +9.7 →
NOT A PARALLAX-ERROR EFFECT**.

## PREREG43.md — cycle 39: log10 A_LSP vs V_pec at fixed LSP period (frozen 9ccb60d, 06:23:46 UTC; sha256 in freeze file). Bar |z| >= 3.53
Quantity: log10 A_LSP on V_pec with log10 P_LSP controlled (n 3,063): **+0.0905 ± 0.0089, z +10.1 → SURVIVES AT FIXED LSP
PERIOD** (log P_LSP coefficient +0.094, +6.5σ). Descriptive with log10 P_puls instead: +0.088 ± 0.011 (+8.4σ, n 2,141).
Reading: the LSP-amplitude–kinematics relation is not a period effect.

## PREREG44.md — cycle 40: metallicity-free LSP-amplitude–kinematics relation in all four samples (frozen 53a789a, 06:24:29 UTC; sha256 in freeze file). Bar |z| >= 3.53
Quantity: log10 A_LSP on V_pec with temperature, log d, |sin b|, log10 P_LSP and log10(ϖ/σ) controlled, ϖ/σ > 10:
GALAH +0.110 ± 0.021 (+5.2, n 338), DR19 +0.124 ± 0.028 (+4.5, n 415), APOGEE +0.124 ± 0.013 (+10.0, n 989), Gaia-only
+0.100 ± 0.010 (+9.7, n 2,827). Combined **+0.1109 ± 0.0072 per 100 km/s, z = +15.4**, all four positive at p < 0.05 →
**METALLICITY-FREE LSP-AMPLITUDE RELATION IN ALL SAMPLES**.
Reading: with no spectroscopic metallicity at all (so no readout bias of any pipeline), at fixed luminosity, temperature,
distance, latitude, LSP period and parallax quality, kinematically hotter O-rich giants have larger LSP amplitudes — the same
size (~0.11 dex per 100 km/s) in four independent samples, one never used before. This meets the project's discovery rule.
What it establishes: the paper's population-level effect on LSP amplitude is real and not a metallicity-readout artefact.
What it does not establish: whether the driver is metallicity or age/mass (kinematics tracks both). Blending was checked only
in the Gaia-only sample (cycle 37).

### Scope note for cycles 34–40 (06:28 UTC, at the coordinator's request)
(1) These tests remove only the metallicity-READOUT objection. All four samples are Gaia DR4 LPV-catalogue stars with
amplitudes from the same DR4 Fourier models (disjoint star sets except 41 APOGEE∩GALAH stars; Gaia-only excludes all others),
so a catalogue-entry selection that couples amplitude with kinematics/distance/brightness would be shared and is NOT removed.
lsp-entry's final result: counted from ASAS-SN light curves without the catalogue, the [Fe/H] dependence of the LSP-dominant
fraction is −0.11 ± 0.07 (−1.6σ, gray) versus −0.65 through the catalogue (lsp-entry/RESULTS.md).
(2) The quantity is the LSP AMPLITUDE (log10 A_LSP), not the paper's main quantity (the LSP-dominant FRACTION). Cycle 36
found the fraction does not change with kinematics (presence −1.0σ, dominance +0.4σ); the ratio log(A_LSP/A_puls) was +1.6σ
(cycle 34) and +2.7σ (cycle 7). The earlier wording "meets the discovery rule ... paper's population effect is real" is
narrowed to: "kinematically hotter catalogued O-rich giants have larger LSP amplitudes, independent of any spectroscopic
metallicity".

## PREREG45.md — cycle 41: blending check in all four samples (frozen af36174, 06:25:51 UTC; sha256 in freeze file). Bar |z| >= 3.54
Clean stars (ipd_frac_multi_peak = 0) with log10(phot_bp_rp_excess_factor) controlled, otherwise the cycle-40 / cycle-35 models.
| quantity | GALAH | DR19 | APOGEE | Gaia-only | combined | verdict |
|---|---|---|---|---|---|---|
| W45a log10 A_LSP on V_pec | +0.090 (+4.0, n 215) | +0.114 (+3.6, n 291) | +0.123 (+8.5, n 664) | +0.104 (+7.5, n 1,297) | +0.1096 ± 0.0088, z +12.5 | NOT BLENDING (ALL SAMPLES) |
| W45b K−W4 on V_pec | +0.046 (+2.4, n 253) | +0.053 (+2.3, n 346) | +0.050 (+2.9, n 788) | +0.058 (+3.2, n 1,539) | +0.0515 ± 0.0095, z +5.4 | NOT BLENDING (ALL SAMPLES) |
Reading: neither kinematic relation is produced by blended light; both keep their size among stars with a single clean
image, and all four samples now agree in sign for both quantities. Scope note above (catalogue entry; amplitude ≠ fraction)
still applies.

## PREREG46.md — cycle 42: the paper's main quantity (LSP-dominant fraction) vs kinematics, four samples (frozen d104c68, 06:32:21 UTC; sha256 in freeze file). Bar |z| >= 3.54
| quantity | GALAH | DR19 | APOGEE | Gaia-only | combined | verdict |
|---|---|---|---|---|---|---|
| D46a LSP-dominant (0/1) on V_pec | +0.040 (+1.3, n 541) | +0.113 (+3.3, n 635) | +0.039 (+2.1, n 1,525) | +0.000 (0.0, n 4,734) | +0.028 ± 0.011, z +2.6 | inconclusive |
| D46b LSP present (0/1) on V_pec | −0.031 (−1.0) | +0.052 (+1.7) | +0.006 (+0.3) | −0.017 (−1.1) | −0.003 ± 0.010, z −0.3 | NO CHANGE |
Reading: without any metallicity, the paper's main quantity (LSP-dominant fraction) shows at most a weak rise with kinematics
(+2.6σ, below the bar; none in the untouched Gaia-only stars), while the LSP AMPLITUDE rises strongly (+15.4σ, cycle 40). So
the metallicity-free evidence supports a population effect on LSP amplitude, not clearly on the dominant fraction — in line
with lsp-entry's finding that the fraction effect nearly vanishes when counted without the catalogue.
