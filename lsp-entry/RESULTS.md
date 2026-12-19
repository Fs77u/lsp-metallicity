# RESULTS (lsp-entry) — catalogue-entry bias of the LSP–[Fe/H] association

Updated continuously. Freeze records: PREREG_FREEZE.txt (PREREG1, PREREG2: 04:30:55 UTC), PREREG3_FREEZE.txt (04:36:35 UTC).
(The "written at" times inside the PREREG files were estimates; the freeze records are authoritative.)

## Recorded decisions after freezing (none looked at a [Fe/H] slope)
- PREREG1: catalogue ellipsoidals (Eq. 9) removed from the universe, as in the paper and audit/scripts/a09; 10,194 of 10,487 giants
  remain after this and the gaia_source match.
- PREREG2 pipeline FIX 1 (sanity stage, ASAS-SN, 612 light curves, before any slope): the first run put most dominant periods at the
  2000-d grid edge (long-term drifts). A linear trend is now removed before the periodogram and the longest period is 1500 d.
  After the fix, agreement with DR4 labels for catalogued stars: 10/16 DR4 LSP-dominant also LSP-dominant in ASAS-SN, 16/22 DR4
  non-LSP also non-LSP. No further change.
- PREREG2 stopping rule (fixed 04:42 UTC, before any light-curve slope was computed): downloads are slower than planned
  (ASAS-SN ~65 stars/min, Gaia epoch ~30 stars/min, both in random order). The C-tests are run once, on whatever is downloaded at
  06:15 UTC. No earlier look.
- PREREG2 Gaia-epoch part (decided 05:37 UTC, sanity stage, before any slope): on 2,485 downloaded universe giants the pipeline
  agrees badly with the DR4 labels (55 of 189 DR4 LSP-dominant stars recovered; it picks 10–40 d alias peaks of Gaia's sampling where
  DR4 finds 300–450 d; 88% of non-catalogued giants come out 'variable' because the epoch errors are small). Fixing aliasing needs
  more than the time left, so the Gaia-epoch C-tests are NOT run. ASAS-SN (MAIN) is run as planned.
- ZTF: only 415 universe giants are in the ZTF sky and fainter than its saturation (G > 12.5); not done. OGLE: the GALAH giants are
  saturated in OGLE (I < ~12) and OGLE publishes light curves only for its catalogued variables, so no catalogue-free OGLE test.
- PREREG3 sample X: the anonymous Gaia archive stops async jobs after 60 s, so X is fetched in 400 source_id chunks (sync), and the
  M_Ks cut is applied after a separate 2MASS step (same cut as written).

## PREREG1 (GALAH universe, N = 10,194; 1,448 catalogue entrants, 720 LSP-dominant) — results/prereg1.json
| quantity | beta([Fe/H]) | z |
|---|---|---|
| B0a P(entry | giant) | −0.71 ± 0.06 | −11.6 |
| B0b P(LSP-dominant | entrant) (paper estimand) | −0.25 ± 0.10 | −2.6 |
| E1 entry at fixed sigma_G, G, n_obs, M_Ks | −0.25 ± 0.08 | −3.1 |
| **E2 IPW-corrected (MAIN)**, floor 0.05 (3,482 giants in support) | **−0.64 ± 0.14** (bootstrap 300) | **−4.4** |
| E2 floor 0.02 / 0.10 | −0.69 ± 0.15 / −0.41 ± 0.14 | −4.4 / −3.1 |
| E2 any-score entry | −0.65 ± 0.08 | −8.6 |
**Verdict E2: "survives the entry correction".** The correction makes the slope steeper, not flatter: giants with small overall
variability are rarely catalogued, and among them the metallicity dependence is strongest (exploratory below).
Assumption (stated in advance, not testable with PREREG1 data): at fixed sigma_G, G, n_obs, M_Ks and [Fe/H], LSP status does not depend
on catalogue entry. PREREG2 tests this with light curves.

Exploratory (not pre-registered), entrants split into thirds of sigma_G (0.5-mag M_Ks bins): beta = −0.85 ± 0.21 (least variable),
−0.31 ± 0.17, +0.22 ± 0.16 (most variable). Same pattern as the A_puls bins of v4 (effect lives at small amplitudes).

## PREREG3 R2 (catalogue-free variability, no catalogue used) — results/prereg3_galah.json
GALAH (discovery): d log10 sigma_G / d[Fe/H] = −0.109 ± 0.007 dex/dex (HC1), z = −16.0, N = 10,347 → passes |z| > 2.81.
Replication in X: pending.

## PREREG4 (round 3) — GALAH part (results/prereg4_galah.json)
Catalogue-free slope of log10 sigma_G on [Fe/H] by M_Ks bin (dex/dex): [−3.5,−2.5) −0.033 ± 0.003 (N 19,023); **[−4.5,−3.5) MAIN
−0.058 ± 0.004 (z −13.7)**; [−5.5,−4.5) −0.102 ± 0.008; [−6.5,−5.5) −0.130 ± 0.014; < −6.5 −0.074 ± 0.039. R5 (M_Ks < −4.5, +Teff,
+BP−RP): −0.299 ± 0.008. The relation is present far below the LSP luminosities and grows with luminosity. Replication in X pending.

## PREREG5 (round 4) — measurement-effect checks
- **R7 dwarfs (MAIN): +0.072 ± 0.004 (z +19.1), N 27,481** — the opposite sign of the giants, at a similar sigma_G level (median
  2.6 mmag vs 2.8 mmag for the faint giants). Verdict: "not a generic measurement effect". (Metal-rich dwarfs vary more, as expected
  from activity and from the Kepler granulation scaling.)
- R8 bright half (G < 11): −0.130 ± 0.013 (z −10.2); faint half −0.102 ± 0.008. Verdict: "present where noise is smallest".

## PREREG6 (round 5) — faint giants at fixed log g and Teff (GALAH)
R9: −0.076 ± 0.008 (z −9.3, N 19,023); R10 (+BP−RP): −0.087 ± 0.009. Kepler red giants show the opposite sign at fixed log g, Teff,
mass (Corsaro et al. 2017; Tayar et al. 2019; Mallick et al. 2026). Replication in X pending.

## PREREG7 (round 6) — close binaries (GALAH)
R11 faint single-looking giants (RUWE < 1.2, >= 10 RV transits, RV gof < 4; 77% of the faint giants): −0.043 ± 0.006 (z −7.1, 57% of R9)
→ "not explained by close binaries". R12: P(RV-variable) does not depend on [Fe/H] here (+0.04 ± 0.15). R13 luminous single:
−0.066 ± 0.007 → "not explained". Exploratory: the 593 RV-variable faint giants alone give −0.17 ± 0.04, so binaries add to the slope
but do not make it.

## PREREG8 (round 7) — mass (GALAH; replication pending)
**R14 (MAIN): faint single-looking giants + log g + Teff + log10(mass): −0.045 ± 0.008 (z −5.7, N 14,595)** → in GALAH:
"Gaia contradicts the Kepler granulation–metallicity scaling at fixed mass, log g, Teff". Mass coefficient ≈ 0 (+0.02 ± 0.03), log g
coefficient −0.27 ± 0.02 (lower gravity, more variable, as granulation scaling expects). With log age instead: −0.039 ± 0.006.
corr([Fe/H], log mass) = 0.47 in these stars (GALAH masses are isochrone-based and use [Fe/H], a limit).
Discovery level for K = 21: |z| > 3.03 → passed in GALAH. Not a discovery until replicated in independent data (R15, sample X).

## Replication in sample X (PREREG3/4/6/8; Andrae XP [M/H]; results/prereg3_r2.json, prereg4.json, prereg6.json, prereg8.json)
X: 450,000 random (lowest random_index) of 1.65 M XP cool giants with DR4 plx/err > 5 and 8 < G < 14, after the loose M_G < 1 cut and
removal of MC regions and GALAH-universe stars; 2MASS matched; M_Ks < −2.5 kept (300,000 cap reached); M_Ks < −4.5: 168,646 (no
further cap needed). No extinction correction for M_Ks in X (stated limit).
| test | GALAH (discovery) | X (replication) | verdict by rule |
|---|---|---|---|
| R2 raw, M_Ks < −4.5 | −0.109 ± 0.007 | **+0.032 ± 0.002** | not replicated (opposite sign) |
| R4 MAIN bin [−4.5,−3.5) raw | −0.058 ± 0.004 | **+0.061 ± 0.002** | gray (opposite sign in X) |
| R5 +Teff +BP−RP | −0.299 ± 0.008 | −0.480 ± 0.002 | replicated by rule, but strongly collinear (XP Teff, [M/H] and BP−RP come from the same spectra): not trusted |
| R9 faint + log g + Teff | −0.076 ± 0.008 | −0.016 ± 0.004 (z −4.0) | replicated by rule |
| R10 + BP−RP | −0.087 ± 0.009 | −0.041 ± 0.005 | replicated by rule |
| **R14/R15 faint single + log g + Teff + log mass** | **−0.045 ± 0.008 (z −5.7)** | **−0.026 ± 0.004 (z −5.9)** (FLAME mass, RUWE < 1.2) | **criterion met formally** |
X raw bins: [−3.5,−2.5) +0.038; [−4.5,−3.5) +0.061; [−5.5,−4.5) +0.087; [−6.5,−5.5) +0.072; < −6.5 −0.084.
Exploratory: the positive raw X slope is not a Galactic-plane effect (|b| > 20°: +0.13 luminous, +0.056 faint), not a magnitude-range
effect (11 < G < 13.5: +0.045), and stays positive in a GALAH-like southern footprint (+0.13).

## PREREG10 R18 — same GALAH stars, both metallicity scales (results/prereg10.json)
Luminous: GALAH [Fe/H] −0.105 ± 0.007, XP [M/H] −0.143 ± 0.007; faint: −0.032 ± 0.003 and −0.010 ± 0.003. Verdict (both bins):
**"the samples differ, not the scales"**. Exploratory: GALAH-observed stars selected by the XP Teff/log g cuts instead still give ≤ 0.
So the GALAH stars and the non-GALAH all-sky stars behave differently; the reason is not found (GALAH's target selection is the main
suspect). Because the more basic tests (R2, R4) reverse sign between samples, the R14/R15 pass is NOT called a discovery.

## PREREG9 — fast vs slow variability (1,500 faint single GALAH giants, Gaia DR4 epochs; results/prereg9.json)
- **R16 fast (pairs < 0.5 d, granulation-like): +0.126 ± 0.065 (z +1.9) → "unclear"**, but on the Kepler side (metal-rich more variable).
- R17 as written: the 30-day running-median residual measures variability FASTER than 30 d (the label "slow" in PREREG9 was a mistake
  in the definition); one star had a zero value and was dropped: +0.082 ± 0.051 (z +1.6) → "unclear", also on the Kepler side.
- Exploratory: total epoch scatter −0.059 ± 0.028; the truly slow part sqrt(total² − fast²) −0.115 ± 0.049.
Reading (exploratory): the negative sigma_G slope of faint giants comes from slow (months to years) variability; on granulation time
scales the sign agrees with Kepler. So the "contradicts Kepler" reading of R14 is withdrawn.

## PREREG3 R1 / R3 — catalogue-entry correction replicated in X (results/prereg3.json)
X luminous giants (M_Ks < −4.5, catalogue ellipsoidals removed): 32,568 entrants, 13,735 LSP-dominant.
| | X | GALAH |
|---|---|---|
| B0a P(entry | giant) | −0.55 ± 0.02 | −0.71 ± 0.06 |
| B0b P(LSP-dom | entrant) | −0.38 ± 0.03 | −0.25 ± 0.10 |
| R3 = E1 entry at fixed sigma_G | **−0.79 ± 0.03 (z −30)** | −0.25 ± 0.08 |
| **R1 = E2 IPW-corrected** | **−0.41 ± 0.045 (z −9.1, bootstrap 100)** | **−0.64 ± 0.14 (z −4.4)** |
**R1 verdict: replicated.** With K = 24 hypotheses the discovery level is |z| > 3.08 (p < 0.05/24); E2 GALAH (z −4.4) passes and R1 X
reproduces it (z −9.1). By the user's rule this is the one result of the session that counts as a finding: **the LSP–metallicity
association is not created by Gaia catalogue entry; correcting for entry (by variability, brightness, number of observations,
luminosity) leaves it negative and in both samples makes it at least as strong as before.** Caveat: the correction assumes that, at the
same Gaia variability, brightness, n_obs, luminosity and [Fe/H], LSP status does not depend on entry (PREREG2 tests this directly).
R3 verdict: replicated — at the same variability, metal-rich giants are catalogued less often (both samples).
Exploratory (same variants as PREREG1, applied to X, point values only): beta_IPW floor 0.02 −0.22, floor 0.05 −0.41, floor 0.10 −0.50.

## PREREG2 — ASAS-SN, LSPs found without the Gaia catalogue (results/prereg2_asassn.json; run once at 06:21 UTC on the 9,369 light
curves downloaded by 06:15:07 UTC, a random subset; 4,877 usable after the pre-registered cuts and the ellipsoidal removal)
Agreement with DR4 labels in catalogued stars: 188 of 375 DR4 LSP-dominant also LSP-dominant in ASAS-SN; 87 of 381 DR4 non-LSP called
LSP-dominant (64% agreement overall). [Corrected 07:10 UTC: the first version of this line misread the cross-table as 188/275 and
187/481; the C-test numbers were not affected.]
| test | beta([Fe/H]) | z | verdict |
|---|---|---|---|
| **C1 (MAIN) P(LSP-dom | giant), all usable giants** | **−0.11 ± 0.07** (bootstrap ±0.07) | −1.6 | **gray** |
| C2 P(LSP-dom | ASAS-SN variable) | −0.13 ± 0.09 | −1.5 | gray |
| C3 equal sensitivity | +0.06 ± 0.11 | +0.5 | not seen |
| C4 giants NOT in the DR4 catalogue (descriptive) | +0.13 ± 0.08 | +1.6 | — |
| catalogue-based P(LSP-dom LPV | giant), same stars | −0.65 ± 0.10 | −6.5 | — |
| variant Eq. 10 f = 0.5 / 2 | −0.08 ± 0.07 / −0.10 ± 0.07 | | |
| variant period ratio 4–15 | −0.41 ± 0.09 | −4.7 | (variant, not used for the verdict) |
**Reading.** Counted from external light curves, without the catalogue, the association is much weaker than counted through the
catalogue in the same stars (−0.11 vs −0.65). Among giants the catalogue leaves out, the LSP fraction rises slightly with [Fe/H]
(+0.13 ± 0.08), which is the direction the entry-bias worry predicts. This is in tension with PREREG1/3, whose correction assumes that
entry does not depend on LSP status at fixed Gaia variability. The ASAS-SN test is noisier (0.02–0.03 mag precision, V band, ~2,000-d
baseline for only 52% of stars) and its LSP labels agree with DR4 for only 64% of catalogued stars, which dilutes slopes; the period-ratio variant stays
clearly negative. So the referee's concern is NOT resolved by this session; the external evidence is weak and mixed.
Gaia-epoch C-tests: not run (pipeline failed the sanity check, see top).

## PREREG4 R6 — coherence (ASAS-SN only; results/prereg4_r6.json)
Lomb–Scargle peak power vs [Fe/H] at fixed light-curve scatter: −0.0086 ± 0.0022 (z −3.9; metal-poor giants vary more regularly).
Passes the discovery-sample level, but the replication sample (Gaia epoch) could not be used → not a finding.

## Scorecard (K = 24 with verdict rules; discovery = |z| > 3.08 and same-sign replication at z beyond 1.645 in independent data)
- E2 (GALAH) + R1 (X): IPW entry correction keeps a negative slope — formal criterion met; but the external C1 test is gray and C3 shows
  nothing, so the physical reading is uncertain.
- R3 + E1: at fixed Gaia variability, metal-rich giants enter the catalogue less often — met (−0.25, −0.79).
- R2, R4: catalogue-free variability vs [Fe/H] — not replicated (opposite sign in X).
- R5, R9, R10, R14/R15: met by rule, but downgraded because R2/R4 flip sign between samples and R5 is collinear.
- R7 (dwarfs opposite sign), R8, R11, R13: as listed above. R12: no metallicity dependence of the RV-variable fraction.
- R16, R17: unclear (both on the Kepler side). R18: the samples differ, not the metallicity scales.
- C1, C2: gray. C3: not seen. R6: discovery sample only.

## PREREG12 — round 11: misclassification of the ASAS-SN labels (results/prereg12.json; freeze 07:02:57 UTC)
M1 calibration (756 catalogued stars, DR4 label as reference): **Se = 0.50 ± 0.03, Fp = 0.23 ± 0.02** (least-variable third:
Se 0.30, Fp 0.22). Differential: P(correct) vs [Fe/H] is −0.50 ± 0.20 in DR4 LSP stars and +0.51 ± 0.22 in DR4 non-LSP stars, i.e.
metal-poor stars are more often called LSP by ASAS-SN whether or not they are LSP stars (both ~2.5σ). That bias would make the observed
ASAS-SN slope more negative, not less.
M2 forward model (1000 sims each, Se/Fp from bootstrap): observed C1 slope median [2.5%, 97.5%]:
beta_true 0: +0.000 [−0.131, +0.128]; −0.2: −0.014 [−0.147, +0.106]; **−0.4: −0.036 [−0.170, +0.089]**; −0.6: −0.056 [−0.192, +0.084].
Observed −0.106. **M2 verdict: "consistent with a true slope of −0.4 diluted by misclassification"** — but it is equally consistent
with 0: with these Se/Fp the labels keep only ~9% of a true slope, so the ASAS-SN C1 test has essentially no power.
**M3 verdict: "not seen"** — the corrected likelihood is not identified (Se − Fp = 0.27 and the observed LSP fraction of non-catalogued
giants, 0.195, is below Fp, so the model puts almost no true LSPs there); bootstrap SE ~6,000. Not a usable estimate.
Exploratory (Fp for non-catalogued giants is unknown, scanned; Se = 0.50): observed C1 under beta_true 0 / −0.4:
Fp 0.05: [−0.12, +0.13] / −0.23 [−0.37, −0.09]; Fp 0.10: [−0.13, +0.13] / −0.18 [−0.35, −0.02]; Fp 0.15: [−0.14, +0.14] / −0.12 [−0.25, +0.04].
Only if quiet non-catalogued giants have a false-positive rate near 5% does −0.106 start to disfavour −0.4 (it sits at the 97.5% edge).
**Bottom line of round 11: the ASAS-SN result neither confirms nor refutes the entry-corrected slope.** The external test needs labels
with much better Se − Fp (better photometry or a stricter LSP definition calibrated in advance).

## Recorded decisions (07:15 UTC, before any PREREG11/13 number was computed)
- PREREG11 stopping rule: S1/S2 are run once, at the same time as PREREG13 (first run after 08:30 UTC), on whatever epoch light curves
  are downloaded by then (both new downloads are in random order). Code: code/prereg11.py (written before any S number was seen).
- Gaia epoch downloads run at ~25 stars/min (archive limit with 12 parallel requests).
- 07:15 UTC: work stopped on the user's instruction (this channel is used only while the astronomy channel is rate-limited).
  PREREG11 and PREREG13 were NOT run; no S or T number was computed. All downloads stopped (resumable).
