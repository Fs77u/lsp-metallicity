# Response to the third external report (on version 3, verdict "reject")

Version 4 of the manuscript answers this report. New checks were pre-registered in `audit/referee5/PREREGISTRATION.md`
(commit 358951d, pushed before any of its numbers were computed); results are in `audit/referee5/results/` and
`audit/referee5/REPORT.md`. Labels: **[fixed]** valid, changed in v4; **[new test]** answered by a new analysis;
**[partly]** partly valid or partly answered; **[disagree]** with the reason; **[open]** valid but not resolved in v4.

We accept the main thrust of the report. Version 4 changes the title and abstract: the result is now presented as a weak
association between LSP incidence and *measured* metallicity that we cannot yet separate from catalogue-entry selection,
amplitude-dependent detection, a spectroscopic bias common to variable giants, or the temperature/C/O degeneracy.
The detection-corrected slopes are no longer used, and the "conservative estimate" statements are withdrawn.

**APOGEE sample used in v4.** The APOGEE DR17 catalogue (data.sdss.org) could not be downloaded in this round (every connection was reset). The APOGEE refits therefore use the 2,723-star sample rebuilt from the project's APOGEE×DR4 table (`stage4_apogee_stars.parquet`), with DR4 Fourier models re-fetched from the Gaia archive (`audit/referee5/make_apogee_from_project.py`); it reproduces β = −0.359 ± 0.115 exactly. This is a deviation from the pre-registration, which named the audit's fresh build (2,724 stars). Only T6(a) remains pending.

## Part 1: items of the first and second reports

**R1-1 (variability bias).** [open] Unchanged in substance; the abstract and conclusions now name it as one of four
unresolved alternatives. New: GALAH and DR19 cross-calibration with XP (below, R3-3).

**R1-2 (MC and bulge).** [fixed/partly]
- The "same 588 stars, I and G slopes agree" statement of the v3 response had no number in the paper. v4 gives them (Sect. 6.3):
  +0.01 ± 0.05 (I) and +0.05 ± 0.04 (G) at fixed M_Ks, +0.15 ± 0.05 and +0.15 ± 0.04 at fixed ΔK (`audit/bulge_band/REPORT.md`).
  In this subsample the fixed-M_Ks slope is consistent with zero, not with the field sign; the paper now says so.
- The v1 sentence that the detection-corrected Galactic slopes (−0.8 to −1.8) predict SMC/LMC odds ratios of 1.3–2.1 and are
  disfavoured is restored (Sect. 4.5), and the detection-corrected values are no longer used anywhere (Sects. 4.5, 6.1,
  Conclusion 3, Fig. 4).
- The fixed-ΔK sign difference between field (−0.30) and bulge (+0.24) LSP-amplitude slopes is now stated as unexplained (Sect. 6.3).
- A joint Galactic + Magellanic model is still not done. [open]

**R1-3 (degeneracies).** [partly] New: the cool-star cut (T1). The inconsistent temperature behaviour across samples
(Kepler −120 K, clusters +50 K, pooled fit +0.036 per 100 K) is now stated explicitly and called unexplained (Sect. 4.3).
Independent T_eff (SED/interferometry) is still missing. [open]

**R1-4 (Berkson).** [fixed] The observed value compared with the null is now given with the bin edges of the null
simulation (−0.48 ± 0.11; the v3 response quoted this value, the v3 text quoted −0.46 ± 0.12 from a different binning).
Non-cumulative bins of the dominant amplitude, computed by the pre-registered null simulation in v3 but not reported, are now
given (Sect. 4.3): the excess over the null is largest at 0.02–0.05 mag (−0.9 to −1.0), small at 0.01–0.02 mag, reversed in
the quietest stars (0.005–0.01 mag, +0.50 ± 0.43 against a null of −1.19, few stars) and absent above 0.05 mag.

**R1-5 (Eq. 10, aliases, emulator).** [partly] The paper now states that the APOGEE result vanishes at f = 0.5
(−0.09 ± 0.11) and that stars between 0.5 and 1 times the boundary carry most of the APOGEE signal. Sequence-D definition,
injection–recovery with real DR4 epoch photometry and Horvitz–Thompson error propagation remain open. [open]

**R1-6 (globular clusters).** [fixed/new test] The cluster test is no longer called a confirmation; with the pulsation amplitude held fixed it reverses sign (Part 3.3). Sect. 4.7 states that both
the amplitude confound (+0.71 ± 0.07, i.e. a factor ~5 in amplitude per dex) and the growth of period-less score-1 members at
low [Fe/H] (−0.76 ± 0.25) act in the direction of the effect, and that the clusters have not been corrected with an
injection–recovery model. The homogeneous APOGEE cluster scale (Mészáros et al. 2020) and Clement (2001) matching are named
as open checks; the GLMM is not done. [open]

**R1-7 (luminosity control).** [fixed] The −0.39/−0.41 difference is explained (bin edges on a fixed grid vs starting at the
faintest star; Sect. 4.3). Latent-variable model and ΔK-binned slopes per survey: [open].

**R1-8 (parallax, SIMEX, Kepler, pre-registration, binaries).** [fixed] Commit 862617d is added to the footnote; the
Fig. 6(c) panel (the ν_max-mass test) is removed, and the sign change of the comparison sample in that panel is described in
the text. SIMEX with spatially correlated errors and multiple-comparison correction: [open].

**R1-9 (Pawlak 2024).** [fixed] The figure label now reads Pawlak+2024. Re-analysis under identical matching: [open].

**R1-10 (LLM-led analysis).** [partly] No change in substance; this response lists every number that changed between v3 and v4.

**R1-11 (references).** [fixed] The v3 response wrongly listed Jönsson et al. (2020) as cited. v4 cites Jönsson et al. (2020,
AJ 160, 120), Mészáros et al. (2020, MNRAS 492, 1641), McDonald & Trabucchi (2019, MNRAS 484, 4678) and Zhang, Green & Rix
(2023, MNRAS 524, 1855). Corsaro et al. (2017), Ardern-Arentsen et al. (2025) and Kushwahaa et al. (2026) are still not
cited: we did not re-verify their bibliographic details in this round. [open]

**R2-1 (paired XP–APOGEE; missing-XP stars).** [partly] In the other two surveys the stars without XP give −0.88 ± 0.43 (GALAH, 92 stars) and −0.67 ± 0.47 (DR19, 150 stars), so the positive APOGEE value (+0.91 ± 0.46) is most likely a fluctuation. T3 anatomy (166 stars of the original pipeline): the only difference surviving Bonferroni is the number of G epochs (median 569 vs 658, KS p < 1e−4); RUWE, |b|, dominant amplitude and Teff differ nominally (p = 0.008–0.02); G, BP−RP, [Fe/H], M_Ks do not. The BP/RP excess factor could not be fetched (query error) and is untested. Only 5 of the 166 are among the 27 top-|DFBETA| stars, which are mostly metal-poor ([Fe/H] ≈ −1.75), warm (4,180 K) non-LSP giants; removing the top 1% gives −0.51 ± 0.12 (audit code; v3 quoted −0.56 from the project code), and removing both groups −0.61 ± 0.13.

**R2-2 (GC [Fe/H] ≤ −1.5).** [fixed] Fig. 7 (left) now has the [Fe/H] ≤ −1.5 row (δ = −0.06 ± 0.07, N = 74) and the APOGEE row.

**R2-3 (visit test).** [fixed] "Wrong sign" is removed. Sect. 4.8 now says that the phase-sampling bias has the sign of the
effect but is ~1e−4 dex, and that the (S/N)²-weighted mean phase and an ASPCAP-based check were not computed. [open: these two]

**R2-4 (carbon stars, score).** [partly] score_lpv splits for GALAH (score 3: −0.35 ± 0.13; score 4: −0.16 ± 0.16) and DR19
(−0.55 ± 0.13; −0.41 ± 0.19) are added (exploratory, `x_score.py`); score 4 is shallower in every survey but negative. Carbon-star
removal in the XP wide sample and the bulge, and RV-period LSP classification for score 4: [open].

**R2-5 (mass, MC depth, bulge, harmonics).** [fixed] The A2/A1 difference is now given as 0.095 ± 0.016 (0.386 − 0.291; the v3
response wrote +0.090, a rounding of an earlier value). The bulge DR4/OGLE factor-of-three difference is stated as not understood,
with possible causes. Field mass indicator and MC amplitude under M_K vs ΔK: [open].

**R2-6 (figure/text inconsistencies).** [fixed]
- Table 1: duplicates counted once (T4), N(LSP) for The Payne added; the combined N no longer double-counts. Combination with duplicates counted once (43 APOGEE–GALAH stars of the main sample, 15 GALAH–DR19; kept in GALAH by the pre-registered rule): −0.38 ± 0.06 (χ² = 3.5, N = 7,176).
- 2,541 vs 2,557: probable cause stated in Sect. 4.2 (see Part 2).
- Fig. 4 redrawn with all surveys, the combined value and the amplitude splits; the selection-corrected rows are removed; the
  caption now names the pre-registered rows correctly.
- Fig. 6 left (Fig. 7 in the numbering of the report) redrawn with the [Fe/H] ≤ −1.5 and APOGEE rows.
- Table 2 footnote explains the −0.36/−0.38 reference (bin edges of the audit code).
- Table A.1 extended (GALAH, DR19, SkyMapper; XP vs APOGEE N = 2,541).
- Appendix C: z values are written with explicit signs (the PDF text extraction dropped the minus sign; z = −2.4 is computed on
  ln OR including the ±0.06 uncertainty of the prediction; without it one obtains −2.5 as the referee did).

**R2-7 (1D MLT, DR4 products).** No change. **R2-8 (references).** See R1-11.

## Part 2: new contradictions and overstatements

- **Table 1 duplicates and N.** [fixed] See T4.
- **−0.39 vs −0.41.** [fixed] Bin-edge choice; stated in the text as an indication of the size of arbitrary choices.
- **"Fixed in advance" for an unanticipated effect.** [fixed] Sect. 4.3 now says that the headline rule (inverse-variance mean
  with flag-free DR19) was written after the flag effect was found but before the combination was computed (commit 7e3200e), so
  the choice of the flag-free sample is post hoc.
- **2,541/2,557 (183/166).** [partly] Probable cause: the re-analysis matched the XGBoost table, which is indexed by DR3 identifiers, through DR4 identifiers, and 19 stars of the main sample changed identifier between DR3 and DR4 (`audit/REPRODUCIBILITY.md`); together with the one-star difference of the samples (2,724 vs 2,723) this accounts for the 17-star difference. The paper states this as probable; `t_apogee.py` counts the identifier changes among the stars without XP to confirm it (pending).
- **Old figures and small errors.** [fixed] Fig. 4, Fig. 7 left, Table 2 footnote, Table A.1, Appendix C sign, A2/A1, −0.46/−0.48,
  Jönsson 2020, footnote commit — all corrected (see R2-6).
- **Detection-corrected −0.8 to −1.8 and "conservative".** [fixed] Withdrawn (Sects. 4.5, 5, 6.1, 7).
- **"Wrong sign".** [fixed] See R2-3.
- **T_eff sign contradictions (Kepler −120 K, clusters +50 K, pooled +0.036/100 K).** [fixed in text, open in substance]
  Stated in Sect. 4.3 as unexplained, pointing to spectroscopic T_eff systematics of variable giants and/or different RGB/AGB mixes.
- **Eq. 10 vs period-ratio behaviour with +T_eff.** [new test] Same 1,842 APOGEE stars with ≥ 2 periods: Eq. 10 −0.37 ± 0.14 → +T_eff
  −0.14 ± 0.20, whereas the period-ratio slope goes −0.39 → −0.72 (v3). The two definitions respond to T_eff in opposite directions in the
  same stars. Exploratory in the other surveys: GALAH, both weaken (Eq. 10 −0.23 → −0.14; ratio −0.16 → −0.08); DR19, ratio steepens
  (−0.62 → −1.11), Eq. 10 unchanged (−0.51 → −0.54). The paper states that a temperature term with such unstable behaviour cannot
  decide between metallicity and temperature.
- **GALAH T_eff matching (70%).** [fixed] The pre-matching GALAH difference is −0.090 ± 0.021 dex (matched in M_Ks alone), twice
  the APOGEE value although the slope is shallower, because the GALAH [Fe/H] distribution is wider (σ = 0.57 dex against
  0.35 dex in APOGEE and 0.36 dex in DR19).
- **Title.** [fixed] New title: "Long secondary periods and metallicity in Galactic red giants: a weak association not yet
  separated from selection effects".

## Part 3: potentially fatal problems

**3.1 Catalogue-entry bias (β_entry = −0.94 ± 0.08) and A_puls = 0.02.** [partly/open] We agree that this is the most serious
problem, and the abstract and conclusions now say so. The test the referee asks for (LSP rate of all bright giants from external
photometry such as ASAS-SN, ZTF or OGLE, independent of DR4 catalogue entry) was not possible in this round and is the first item of
the open list. What v4 adds: (o) the entry slope is reproduced in GALAH (exploratory: −0.69 ± 0.06 for 10,487 bright cool giants; `audit/referee5/x_galah_entry.py`), so it is not an APOGEE artefact; (i) non-cumulative bins of the dominant amplitude with the null (R1-4); (ii) non-cumulative bins of
the pulsation amplitude A_puls (T2): GALAH −0.86 ± 0.22, DR19 −1.58 ± 0.27 at 0.01–0.02 mag; −0.43 ± 0.31 and −1.93 ± 0.37 at
0.02–0.03 mag; +0.27 ± 0.19 and +0.14 ± 0.23 at ≥ 0.03 mag; APOGEE −1.23 ± 0.32, −1.42 ± 0.34, +0.44 ± 0.21 (combined −1.17 ± 0.15, −1.17 ± 0.20, +0.29 ± 0.12; above 0.03 mag with log A_puls −0.09 ± 0.13). The sign change near 0.03 mag is seen in every survey.
Within a fixed A_puls bin "LSP dominant" means "LSP amplitude larger than the pulsation amplitude", so these slopes also reflect the
larger LSP amplitudes of metal-poor giants. On the Magellanic Clouds: their RGB-tip giants do lie in the A_puls < 0.02 regime, and
the paper now states that this regime is exactly where the Galactic effect lives and where the Clouds do not show it.

**3.2 DR19 flag_bad.** [new test] T6(b): dropping the flags adds 185 stars (78 LSP), which are far more metal-poor than the rest
(median [Fe/H] −0.95/−1.01 vs −0.52/−0.58) and hence have high leverage; alone they give β = −0.16 ± 0.27; their LSP fraction is
0.42 vs 0.47. P(flagged) depends on [Fe/H] (−3.9 ± 0.3 per dex) and on the [Fe/H] × LSP interaction (+1.33 ± 0.41). The referee's
point that 73 added LSP stars move β by +0.27 is therefore explained by their extreme metallicities; which DR19 value is right
depends on whether these metal-poor flagged spectra are reliable, which we cannot decide. The 39.5% vs 5.8% asymmetry (T6a) needs the full DR19 table and the DR17 build and is pending. Note that our reconstruction of the flag-passing DR19 sample from the flag-free one gives 185 added stars (78 LSP) rather than the 179 (73 LSP) of v3, because the pre-registered sample (2,933) was built with a slightly different S/N/Teff selection than the flag-free one; β of the reconstructed flag-passing sample is −0.80 ± 0.13 (v3: −0.82 ± 0.13).

**3.3 Globular-cluster amplitude bias and score-1 dropouts.** [new test — referee right] T7 (pre-registered addendum, commit
abcce9a): with A_puls from the DR4 Fourier models, d log A_puls/d[Fe/H] = +0.61 ± 0.07 in the clusters. Among the 284 cluster LPVs with a
pulsation period, β = −0.99 ± 0.34 without and **+1.00 ± 0.45 with log A_puls** as a covariate (cluster bootstrap). The pre-registered
model, which also includes the 110 stars without a pulsation period through an indicator, is quasi-separated (all of these are LSP stars by
definition) and gives +1.05 ± 0.50 with 28% of bootstrap fits failing (formal verdict "grey"). Split at A_puls = 0.02 mag: −1.8 ± 1.0
(45 stars) below, −0.18 ± 0.40 (239) above. At fixed pulsation amplitude the cluster slope is not negative, so the clusters do not support
the field result; the paper (Sect. 4.7, abstract, conclusions, Figs. 4 and 7) now says so. In the field the same control makes the slope
steeper (GALAH + DR19 stars with a pulsation period: −0.45 ± 0.09 without, −0.69 ± 0.09 with log A_puls; exploratory, `x_field_apuls.py`),
and field pulsation amplitudes decrease with [Fe/H] (−0.07, −0.36 dex/dex) whereas cluster amplitudes increase (+0.61), so clusters and
field behave differently at fixed pulsation amplitude. Injection–recovery correction and the score-1
dropouts: [open].

**3.4 APOGEE sign reversal below 3,500 K.** [new test] T1: GALAH −0.32 ± 0.11 (T > 3,500 K) and −0.44 ± 0.16 (T > 3,700 K);
DR19 flag-free −0.73 ± 0.13 and −0.73 ± 0.20; APOGEE −0.47 ± 0.13 (2,428) and −0.53 ± 0.16 (1,546); combined −0.49 ± 0.07 (6.9σ, pre-registered verdict "robust") and −0.55 ± 0.10. The stars at or below 3,500 K give +0.87 ± 0.42 (APOGEE), +0.13 ± 0.31 (GALAH), −0.20 ± 0.22 (DR19). Removing the coolest giants does not remove the effect.

**3.5 XP amplitude slope reversal in clusters, XP compression.** [partly] The paper no longer says that the XP scale "does not
collapse"; it states the compression (0.57 above −1.5) and the sign reversal of the amplitude slopes as evidence that XP distorts
LPV metallicities non-linearly, and the XP wide-sample results are presented as secondary. [open: a quantitative propagation of
this distortion into the XP slopes]

**3.6 Bulge (DR4 vs OGLE ×3; fixed-ΔK sign).** [open] Both stated as unexplained.

**3.7 GALAH/DR19 cross-calibration.** [new test] T5: XP reads LSP stars lower than the survey at fixed M_Ks by 0.015 ± 0.005 dex
(DR19; APOGEE 0.020 ± 0.005) and 0.029 ± 0.022 dex (GALAH). XP slopes are steeper than the survey slopes for the same stars in both
(GALAH −0.54 vs −0.23; DR19 −0.72 vs −0.55). r(XP, GALAH) = 0.69 only. d[Fe/H]/dlog A_LSP = −0.10 ± 0.07 (GALAH), −0.30 ± 0.03
(DR19), −0.156 (APOGEE). Within-cluster δ for GALAH/DR19: not possible (too few cluster LPVs). [open]

**3.8 f = 0.5.** [fixed] Stated in the abstract and Sect. 4.3.

**3.9 DFBETA top 1% and the 411 visit stars.** [partly] See R2-1: the 27 top-|DFBETA| stars are mostly metal-poor, warm non-LSP giants, 5 overlap with the stars without XP; removing both groups gives −0.61 ± 0.13. The period bias of the 411-star visit subsample: [open]. The period bias of the 411-star visit subsample is acknowledged. [open]

## Part 4: minimum analyses for "major" — status

1. Catalogue entry with external photometry and non-cumulative A_puls bins: bins done (T2); external photometry **open** (first
   priority).
2. DR19 179/1,076 stars, T > 3,500/3,700 K, XP-missing/DFBETA: DR19 added stars done (T6b); 1,076 pending; T_eff cut done for
   all three surveys (combined −0.49 ± 0.07, verdict "robust"); XP-missing and DFBETA done.
3. Cross-calibration and deduplication: done (T4, T5); bulge DR4/OGLE and fixed-ΔK: **open**.
4. GC detection-efficiency correction: injection–recovery **open**; the pulsation-amplitude control (T7) removes the cluster support. Full text/figure audit and reduced claims: done.

## Numbers that changed between v3 and v4
- Title and abstract rewritten (weaker claim; four open alternatives named).
- APOGEE: Table 1 and the combination use −0.36 ± 0.11 for the 2,723-star sample (audit fit code); Sect. 4.2 also quotes the
  pre-registered pipeline uncertainty (±0.12) and the fresh 2,724-star cross-match.
- Combined value: duplicates counted once; N = 7,176 instead of 7,235; β = −0.38 ± 0.06 instead of −0.39 ± 0.06.
- Detection-corrected slopes (−0.8 to −1.8; e^1.1 ≈ 3) removed from Sects. 4.5, 6.1, 7 and Fig. 4.
- Fig. 4: new rows (GALAH, DR19 with and without flags, combined, f = 0.5, period ratio, XP shifted, amplitude splits, bulge DR4/OGLE,
  GC variants, SkyMapper); selection-corrected rows removed.
- Fig. 6: label Pawlak+2024; panel (c) removed. Fig. 7 left: [Fe/H] ≤ −1.5 and APOGEE rows added; right: GC variants added.
- Sect. 4.3: non-cumulative dominant-amplitude bins with the null; version-4 checks (T1, T2, T4, T5, T6b); temperature contradictions;
  −0.41 explanation; post hoc choice of the flag-free DR19 sample.
- Appendix C: A2/A1 difference 0.095 ± 0.016.
- Table A.1: XP vs APOGEE N = 2,541; GALAH, DR19, SkyMapper rows.
- References: + Jönsson 2020, Mészáros 2020, McDonald & Trabucchi 2019, Zhang+2023.

---
# Response to the external re-review of version 4 (verdict: major revision)

We thank the reviewer. Changes are in the current version 4 PDF (branch `claude/lsp-v4-referee5`, commits 50e80f8 and 454a02d).
Two new checks were pre-registered before computing (addendum 2 of `audit/referee5/PREREGISTRATION.md`, commit 2c163c3).

**1. Inconsistent numbers (2,723/2,724; 179/185; χ² 3.7/3.5).** [fixed]
- APOGEE: the sample is 2,723 stars everywhere (audit fit code, β = −0.36 ± 0.11, used in Table 1 and the combination). Sect. 4.2 now
  says explicitly that an independent re-analysis with a fresh DR4 cross-match gives the same value for 2,724 stars. The number 2,724
  now appears only where that fresh cross-match is meant (Sects. 2, 4.2 and the DR19 dropout analysis of Sect. 4.3), and each time it
  is labelled as such.
- DR19: 185 is the number of flagged stars added when the flags are dropped from the sample used for the version-4 checks; 179 was the
  count in the original pre-registered DR19 sample, which was built with slightly different S/N and T_eff limits. The text now explains
  this (flag-passing stars: 2,927, β = −0.80 ± 0.13 in the check sample vs −0.82 ± 0.13 pre-registered).
- χ²: 3.5 (k = 3) is the value for the de-duplicated combination (−0.38 ± 0.06, N = 7,176); 3.7 belonged to the version-3 combination
  with the 58 shared stars counted twice (−0.39 ± 0.06). Both are now labelled.

**2. Framing of the abstract; the pre-registered combination.** [fixed]
- The results paragraph of the abstract now opens with "We find an apparent association, which we cannot yet separate from selection
  effects and systematic errors".
- The pre-registered combination is back in the abstract: β = −0.38 ± 0.06 with the flag-free DR19 value (a post hoc choice) and
  −0.45 ± 0.07 with the pre-registered DR19 value, which makes the three surveys mutually inconsistent (χ² = 12.2, k = 3). The same
  pair of numbers is given in Sect. 4.3.
- Sect. 6.3 (one-dimensional models) is condensed to its conclusion, and conclusion 7 is shortened to two sentences.

**3. Wide binaries: companions in other catalogues.** [done; not testable]
We searched GALAH DR4 (main star table) and Gaia DR3 and DR4 GSP-Spec for all 37 companions. Result: GALAH has none of the companions
(it has 4 of the primaries); DR4 GSP-Spec has 5 values and DR3 GSP-Spec 1, none passing the quality flags (first 13 flag digits 0).
So 0 companions have a usable spectroscopic metallicity, against the 15 required by the pre-registered rule: "not testable". APOGEE/SDSS-V
and LAMOST cannot be queried from this environment, and the XP catalogue of Zhang et al. (2023) on VizieR was unreachable; these remain
open (HANDOFF item). As an exploratory look, Gaia DR3 GSP-Phot [M/H] exists for 11 companions; it shows no relation with the primaries'
metallicities (Spearman ρ = −0.08, p = 0.81) and contains values as low as −3.3, so we do not use it. Sect. 5 (limitations) states this.

**4. Propagation of XP compression and amplitude-dependent offset into β = −0.441.** [done as a proxy]
The wide sample itself could not be re-run in this round (its table is not available in this environment), so the propagation was
simulated on the 2,557 APOGEE stars with XP metallicities, taking APOGEE [Fe/H] as the truth (T9):
- In the field, XP vs APOGEE has an OLS slope of 0.90 (rms residual 0.13 dex); the XP incidence slope is 1.37 times the APOGEE slope
  for the same stars (−0.64 vs −0.47).
- Simulated XP = scale s × Z + γ (log A_dom − median) + noise (0.11 dex), 200 draws each. The factor F = β(XP_sim)/β(Z):
  s = 1: F = 0.90 (γ = 0), 1.04 (γ = −0.23), 1.05 (γ = −0.29); s = 0.77: 1.10, 1.29, 1.30; s = 0.57: 1.34, 1.60, 1.62.
- Corrected wide-sample slope −0.441/F: −0.27 to −0.49 (−0.32 with the empirical field ratio 1.37).
Conclusion, now in Sect. 5, the abstract and conclusion 2: the XP slopes may overstate the effect by up to a factor of about 1.6; none of
the simulated distortions changes the sign, but the constant LSP offset of −0.020 dex (not included in the simulation) would reduce the
slope further (to −0.19 on its own). A full rerun on the wide sample is listed as open.

**5. Parallel exploratory results.** The results of the parallel theory work (pulsation-strength "switch" not supported; GALAH cool-star
scatter ≈ 0.9 dex) are mentioned only as exploratory sentences in Sect. 4.3, with the branch name, and not used for any claim.

---
# Response to the second external re-review of version 4 (verdict: minor revision)

**1. Table A.1, "XGBoost vs DR19 new" (N = 2,962) vs Table 1 "DR19 new (pre-reg.)" (N = 2,933).** [fixed] We checked the count in the
analysis output (`audit/referee5/results/t_galah_dr19.json`, DR19_noflag: 2,962 with XP, 150 without): 2,962 + 150 = 3,112, the
flag-free DR19 sample of Table 1, and r = 0.927. The row is now labelled "XGBoost vs DR19 new (no flags)" with a table note saying it is the
flag-free sample minus the 150 stars without an XP metallicity, and therefore larger than the pre-registered sample.

**2. Abstract: the constant XP offset.** [fixed] The abstract sentence now reads "... although known distortions of the XP scale could make
the XP slope up to about 1.6 times too steep, and correcting for the constant 0.020 dex by which XP reads LSP stars lower than APOGEE would
by itself halve it." This matches Sect. 5 (shift of +0.020 dex: −0.39 → −0.19 over all luminosities, −0.87 → −0.41 near the tip).

---
# Response to the final independent re-review of version 4 (two external referees; preliminary verdict: major revision)

Version 4.2 (commits b29e0eb..71258d2 on `claude/lsp-v4-referee5`; PDF `lsp_metallicity_v4.2_preview.pdf`). New computations were
pre-registered before computing in addenda 3 and 4 of `audit/referee5/PREREGISTRATION.md` (commits c39c788, 95dbd36); results in
`audit/referee5/results/t10_12.json`, `t13_16.json`. We have also used the independent referee's `REQUIRED_MANUSCRIPT_CHANGES.md`
and the parallel globular-cluster analysis (`lsp-gc/`, exploratory for this paper).

**Item 2 (catalogue entry, collider bias).** [partly resolved] New paragraph "Catalogue entry as a collider" at the start of Sect. 5 explains
why conditioning on entry can create a slope of either sign, and that IPW at fixed total variability does not remove the path. New
"Estimand" paragraph in Sect. 3.1 states that β is defined among catalogue members. Worst-case bounds (T16, GALAH, 10,487 bright cool
giants, 13% classified catalogue members): non-entrants all non-LSP −0.76 ± 0.08, all LSP +0.38 ± 0.08, metallicity-dependent fills
−6.3 to +5.3, so the catalogue data do not constrain even the sign among all giants. A forward model of entry is not done (HANDOFF).

**Item 3 (LSP boundary).** [partly resolved] T11 (APOGEE): LSP stars far below the boundary (r < 0.25, 898 stars) give −0.08 ± 0.13
against all non-LSP stars; r = 0.25–0.5 and 0.5–1 give −0.80 ± 0.20 and −1.15 ± 0.23. Metal-poor LSP stars lie closer to the boundary
(d log r/d[Fe/H] = −0.40 ± 0.05) and have fewer competing pulsation periods there (32% vs 47%). f = 0.5 reproduces −0.09 ± 0.11, f = 0.7
gives −0.20 ± 0.11. Text (Sect. 4.3, "The LSP boundary") now says the slope may reflect relative dominance and amplitude rather than
occurrence, and that the period-ratio definition also selects on dominance. T14 decomposition (Sect. 6, new subsection "What would be
needed"): any-period occurrence −0.31 ± 0.12; log A_LSP −0.16 ± 0.02 per dex among LSP stars; dominance given an LSP and a pulsation
period −0.33 ± 0.19 (−0.53 ± 0.20 with log A_puls). No single step carries the slope; occurrence is not separated from detection.
Classification uncertainty is not propagated (HANDOFF).

**Item 4 (heterogeneity).** [resolved] T10: pre-registered set Q = 11.7 (p = 0.003), I² = 0.83, τ = 0.25, DL random effects −0.48 ± 0.16,
HK 95% −1.20 to +0.25 (includes zero); flag-free de-duplicated Q = 3.5, I² = 0.42, −0.38 ± 0.08, HK −0.73 to −0.02. Prediction intervals
are uninformative with k = 3. Cool-star set: −0.50 (−1.02, +0.02) flag-free; −0.61 (−1.59, +0.38) pre-registered. These are in the
abstract, Sect. 4.3, Table 1 (two new rows, footnote c) and conclusion 1; the common-effect values are labelled "for comparison only",
and the "robust" verdict of T1 is qualified. Our recomputed common-effect value with the Table 1 inputs is −0.44 ± 0.07, χ² = 11.7;
version 3/4 quoted −0.45 and 12.2 from slightly different inputs, which is now stated.

**Item 5 (ΔK coupling).** [resolved] T12 (Table A-new "tab:lumcoupling"): M_Ks bins 0.15/0.25/0.5 mag and shifted edges −0.36 to −0.37;
ΔK with tip slopes 0/−0.3/−0.62/−0.9: −0.38/−0.41/−0.45/−0.44; metallicity errors in both variables attenuate (×0.98 at 0.05 dex, ×0.92
at 0.10 dex). T15 null simulation: spurious β +0.01 to +0.02 (spread 0.12) for errors of 0.05–0.20 dex. M_Ks remains primary; the text
explains that at fixed ΔK the coefficient also absorbs 0.62 × the luminosity dependence. Latent-variable regression not done.

**Item 6 (amplitude confounding).** [resolved in text] Sect. 4.7: the adjusted coefficient conditions on part of the outcome definition and
is neither a total nor a direct effect; "fully accounted for" removed; opposite field/cluster responses explained by the opposite signs of
d log A_puls/d[Fe/H]. Parallel analysis (exploratory here): in M_Ks bins the cluster slope is −0.13 ± 0.34 instead of −0.95 ± 0.35, now in
the abstract, Sect. 4.7 and conclusion 4.

**Item 7 (bulge, Clouds).** [resolved in text] Bulge: band agreement "shows that the band is not the cause, not that a metallicity effect
exists"; conclusion 4 now gives the 588-star amplitude slopes (≈0 at fixed M_Ks, positive at fixed ΔK). Clouds: "do not show the higher
LSP odds expected for the SMC … evidence against a metallicity effect of the Galactic size", the only test free of both the catalogue
selection and the field spectroscopy; the exploratory APOGEE amplitude–metallicity trend in the Clouds is mentioned.

**Item 8 (statistics).** [partly resolved] Cluster-robust (HEALPix level 5) SEs: ratio 0.96 (APOGEE) and 0.98 (GALAH) (T13). New Table
(Appendix, "tab:prereg") lists every pre-registered test, commit, criterion and outcome; Sect. 3.3 states that no multiple-testing
correction was applied and that single 2–3σ results should not be read individually. The A_puls = 0 quasi-separation is stated in Sect. 4.3.
Open: several GALAH/DR19 fits report converged = False in the IRLS flag although the estimates are stable; not investigated (HANDOFF).

**Item 9 (APOGEE reconstruction).** [resolved] Sect. 4.2 now says the 2,724-star value is the version-2 audit (−0.359 ± 0.114), and the
version-4 refits use the 2,723-star rebuild from the project's APOGEE×DR4 table, which "reproduces the headline value, but it is not an
independent reproduction from the APOGEE data and is a deviation from the pre-registration".

**Item 10 (title, abstract).** [resolved] Title: "Long secondary periods and measured metallicity in Gaia DR4 long-period variables: a
catalogue-conditional association not yet separated from selection and classification effects". The abstract results paragraph opens with
the catalogue-conditional statement and gives the random-effects intervals; the conclusions paragraph says the association cannot be
attributed to LSP incidence among red giants as a whole. "Weak" removed.

**Other text items from the independent referee.** DFBETA corrected to −0.51 ± 0.12 (−0.56 with the original code); the "to be confirmed"
marker replaced by "not confirmed"; Metallicity-scale paragraph in Sect. 5 (v4.3, corrected after the parallel analysis revised its own reading): on the RVS GSP-Spec scale LSP stars are 0.075 ± 0.013 dex more metal-poor at fixed M_Ks (the earlier "halving" was dilution by GSP-Spec scatter), but GSP-Spec also reads LSP variables 0.14 ± 0.06 dex low within globular clusters, so it is not an independent confirmation. The "metallicity scale" clause was removed from the abstract.
Reference DOIs (Jönsson 2020, Mészáros 2020, McDonald & Trabucchi 2019, Zhang 2023) and the 2026 arXiv references are not re-verified in
this round (HANDOFF). Fig. 4 still shows the common-effect combined value (HANDOFF).

---
# Response to the re-review of version 4.3 (Gemini: accept after one typo; second referee: major revision)

Version 4.4 (`lsp_metallicity_v4.4.pdf`; cover page now reads "Version 4.4"). All changes are text and figure changes; no new analysis.

**A / Gemini: Table 1, 7,171 vs 7,176.** [fixed] 7,176 is correct: the de-duplicated survey samples in the analysis output are 2,680 (APOGEE
without its 43 GALAH stars, `results/t_apogee.json`) + 1,399 (GALAH) + 3,097 (DR19 flag-free without its 15 GALAH stars,
`results/t4_partial.json`) = 7,176 = 2,723 + 1,399 + 3,112 − 58. 7,171 was a stale placeholder in the LaTeX source: it was normally replaced at
build time, but renaming the row in v4.2 broke that replacement, so v4.2 and v4.3 printed 7,171. No star was excluded. Table 1, Fig. 4,
footnote b and this letter now all give 7,176.

**B. Fig. 4 shows the common-effect point prominently.** [fixed] The common-effect rows are labelled "comparison only"; two new rows show the
random-effects estimates with their 95% Hartung–Knapp intervals as open diamonds (−0.38, −0.73 to −0.02; −0.48, −1.20 to +0.25); the caption
explains both. The globular-cluster row in K_s bins (−0.13 ± 0.34, exploratory) was added.

**C. RVS within-cluster comparison under-described; Discussion 6.1.** [fixed] Sect. 5 ("Metallicity scale") now gives the sample (445 members,
73 clusters, 209 LSP stars, score_lpv ≥ 1, not ellipsoidal, clusters with ≥ 2 stars, both GSP-Spec and XP), the model (metallicity on cluster
fixed effects + M_Ks + (BP−RP)_0 + LSP indicator), the uncertainties (cluster bootstrap, 1,000), that GSP-Spec flags were not applied (good flags
only: −0.08 ± 0.08, 110 stars, 30 clusters), that ω Cen and M54 were not removed, the v4-like subset (−0.13 ± 0.07, 306 stars, 62 clusters) and
the GSP−XP difference (−0.11 ± 0.06, 1.7σ, "undetermined"). "True metallicity is equal" is softened to "initial metallicity is expected to be
nearly equal". Sect. 6.1 now says the RVS scale is not independent evidence.

**D. Aims and Introduction.** [fixed] Aims: "We test whether measured metallicity is associated with the probability that the dominant detected
photometric period is classified as an LSP among Gaia DR4 LPV-catalogue members at fixed luminosity, and whether such an association can be
attributed to LSP occurrence itself." The last paragraph of the Introduction states the same catalogue-conditional quantity and refers to the
Estimand paragraph.

**E. Version control.** [fixed] Cover page "Version 4.4, 19 December 2026"; PDF `lsp_metallicity_v4.4.pdf`; this letter; branch
`claude/lsp-v4-referee5`, commit given in HANDOFF.md. Earlier PDFs are kept under their own version names.

**Still open (not changed in 4.4).** Catalogue entry cannot be resolved with the present data (forward model in HANDOFF); this is stated in the
title, abstract, Sect. 3.1 and Sect. 5.

---
# Addendum for version 4.5 (new results from the parallel globular-cluster analysis, `lsp-gc/` rounds 18–19)

Version 4.5 (`lsp_metallicity_v4.5.pdf`) adds, as exploratory results from the parallel analysis (checked against
`lsp-gc/results/round18_results.json` and `round19_results.json`; pre-registration `lsp-gc/PREREG19.md`, frozen 05:37 UTC):
- The low within-cluster reading of LSP stars is specific to the GSP-Spec MatisseGauguin pipeline. The ANN pipeline on the same RVS spectra
  gives −0.003 ± 0.043 (539 stars, 78 clusters; same 518 stars: ANN −0.007 ± 0.041, MG −0.112 ± 0.063, difference 1.5σ). GALAH DR4 +0.006 ± 0.082
  (45 stars, 9 clusters) and APOGEE DR17 −0.009 ± 0.054 (44 stars, 12 clusters); combined −0.003 ± 0.031 (95%: −0.065 to +0.058), blind.
- On ANN, field LSP stars are more metal-poor at fixed M_Ks: DR19 sample −0.067 ± 0.011 (3,086 stars, 6.0σ), GALAH −0.119 ± 0.022 (1,396, 5.5σ).
  These field numbers are post hoc (computed before the criterion was written) and labelled so in Sect. 5.
- Text changed in Sect. 4.4 (one sentence), Sect. 5 ("Metallicity scale") and Sect. 6.1. The reading is limited to: a common spectroscopic bias
  larger than ≈0.065 dex is disfavoured; catalogue entry and classification are not addressed.

---
# Addendum for version 4.6 (parallel analysis `lsp-gc/` rounds 20–22)

Checked against `lsp-gc/results/round21_results.json` (as summarised in RESULTS.md) and `round22_results.json`; PREREG22 frozen 05:42 UTC.
- Blind replication of the field LSP–metallicity difference on Gaia RVS GSP-Spec ANN in the APOGEE field stars: −0.054 ± 0.012 dex (2,625 stars,
  4.5σ; ASPCAP −0.033 ± 0.013). Added to Sect. 5 next to the two post hoc values.
- APOGEE ASPCAP [Fe/H] of LPVs decreases relative to ANN with pulsation amplitude: −0.45 ± 0.04 dex per dex in 1,025 never-used APOGEE LPVs
  (blind, 10.4σ), −0.39 ± 0.02 in the APOGEE field sample, −0.17 ± 0.05 in the Magellanic Clouds; within globular clusters APOGEE −0.32 ± 0.17,
  ANN +0.13 ± 0.09. Added to Sect. 5 ("Amplitude-dependent metallicity bias"), the abstract, conclusion 3 and the caveat on LSP amplitudes in
  Sect. 6. β has not yet been recomputed with the amplitude controlled or on ANN (first item in HANDOFF).

---
# Addendum for version 4.7 (parallel analysis `lsp-gc/` round 23, pre-registered: PREREG23 frozen 05:43:55 UTC)

Checked against `lsp-gc/results/round23_results.json`. The paper's β recomputed with Gaia RVS GSP-Spec ANN metallicities for the same stars:
GALAH −0.72 ± 0.14 (1,396; survey −0.27), DR19 flag-free −0.71 ± 0.12 (3,086; survey −0.53), APOGEE without GALAH stars −0.58 ± 0.13
(2,625; survey −0.31); combined −0.67 ± 0.07 (8.9σ, χ² = 0.6; v4.7 printed ±0.08, the unrounded value is 0.075) against −0.37 ± 0.06. Pre-registered verdict "survives". APOGEE + log A_puls:
ASPCAP −0.63 ± 0.16, ANN −0.49 ± 0.17 (2,064). Added to Sect. 5, abstract and conclusion 3, with three cautions (wider ANN spread at low
[Fe/H] not examined; possible RVS biases outside clusters; catalogue entry and classification not addressed). The survey-metallicity values
remain the main results because they were pre-registered for this paper. The dilution-corrected values in the json are not used (sign
convention problem noted by the parallel analysis). Literature on APOGEE problems for strongly variable AGB stars (e.g. Schultheis et al.
2020, suggested by the parallel analysis) has not been verified or cited yet.

---
# Addendum for version 4.8 (supplementary ANN table)

New Appendix "Supplementary: Table 1 with Gaia RVS ANN metallicities" (Table `tab:ann`), from `lsp-gc/results/table1_ann.md`, checked: the
inverse-variance combinations recompute to −0.671 ± 0.075 (ANN, Q = 0.65) and −0.371 ± 0.063 (survey, Q = 3.67) from the per-survey values.
The main results remain the survey-metallicity values (Table 1). The status of each column (pre-registered in the parallel analysis, written
after the ANN ΔZ results were known; others exploratory) is in the table note. The ANN combination is now quoted as −0.67 ± 0.07 throughout.

---
# Addendum for version 4.9 (parallel analysis `lsp-gc/` rounds 25–27)

Checked against `lsp-gc/results/round25_results.json` and `round26_results.json` (round 27 not used: its interaction term is not
interpretable, as the parallel analysis itself notes).
- Among LSP stars, survey minus ANN metallicity falls with log A_LSP: APOGEE −0.29 ± 0.02, DR19 −0.23 ± 0.01, GALAH −0.01 ± 0.05 (pre-registered,
  verdict "mixed"). On ANN the relation is −0.08 ± 0.04 (APOGEE stars), −0.05 ± 0.02 (DR19), −0.27 ± 0.06 (GALAH). The v4 value
  d[M/H]/dlog A_LSP = −0.156 (APOGEE) is therefore stated in Sect. 5 to be mostly a measurement effect of the H-band ASPCAP analyses.
- Amplitude correction of ASPCAP calibrated on the APOGEE field: works on 1,025 never-used Milky Way APOGEE LPVs (−0.45 → +0.02) but
  over-corrects the Magellanic Clouds (−0.21 → +0.27); verdict "partial". Corrected APOGEE β −0.31 → −0.51 (descriptive). Added as a limitation.

---
# Response to the two re-reviews of versions 4.5–4.7 (both major revision)

Version 4.10 (`lsp_metallicity_v4.10.pdf`). Section numbers below refer to v4.10. Appendices were reordered (A scales, B other
spectrum-independent tests, C Magellanic Clouds, D individual elements, E pre-registered tests, F supplementary ANN table), so the
element appendix is D again and matches the panel labels of Fig. 2(c). Earlier addenda in this letter keep the section numbers of the
version they answered (for example, the v4.5 addendum's "Sect. 4.4" sentence is in the cluster subsection "Direct tests for a variability bias").

**Combined PDF, first page unreadable.** [fixed] The re-review request is now in English, and the combined PDF is built with an embedded
font; the manuscript PDF now carries a Unicode map (`glyphtounicode`), so χ², σ, Δ, τ, β and minus signs survive text extraction.

**Gaia DR4 time base "10 yr" (Sect. 4.6 bulge).** [fixed; factual error] DR4 covers 66 months (about 5.5 yr); the sentence now says the OGLE
time base (8 yr) is the longer one. The period-search lower limit 0.00034 d⁻¹ (≈2,900 d) exceeds the DR4 time base; this is now stated in
Sect. 3.2 and the check against the published DR4 specification is in HANDOFF.

**"r = 0.25–0.5 (22 stars)".** [no change needed] The LaTeX source and the PDF read 227 stars (898 + 227 + 166 = 1,291; `results/t10_12.json`).
The "22" was a text-extraction artefact of the PDF the referee read.

**IRLS converged = False.** [checked] `audit/referee5/x_convergence.py`, `results/x_convergence.json`: for the GALAH, DR19 flag-free and DR19
flagged samples (main and T_eff > 3500 K fits) the non-convergence comes from one to three luminosity bins with 1–5 stars that are all LSP or
all non-LSP (diverging intercepts). Dropping those bins, the IRLS converges and β and its SE are identical to 3–4 decimals (e.g. GALAH
−0.2727 ± 0.1018 both ways; DR19 pre-registered −0.7978 ± 0.1266 both ways); statsmodels Newton and BFGS give the same β. Stated in Sect. 3.1.

**Fig. 2(c) labels "App. D".** [fixed by reordering the appendices]. **Sect. 4.8 "−0.11 ± 0.06".** [fixed] now "for the 518 stars with
both GSP-Spec values". **−0.67 ± 0.07 / 0.08.** [fixed] unrounded −0.671 ± 0.075; ±0.07 throughout manuscript, HANDOFF and this letter.

**MG vs ANN wording, (BP−RP)₀, independence, power.** [fixed] Sect. 5 now says the 1.5σ difference "suggests, but does not establish" a
MatisseGauguin-specific effect; (BP−RP)₀ uses the Harris (1996) cluster E(B−V) with E(BP−RP) = 1.34 E(B−V), no differential reddening;
the two pipelines share spectra and model atmospheres; ANN flags were not applied; the v4-like selection and ω Cen/M54 removal were not
repeated for ANN/GALAH/APOGEE; overlapping stars make the combined SE optimistic; the combined 95% interval (−0.065, +0.058) does not exclude
a 0.02–0.04 dex common offset and its lower end is close to the DR19 field ANN value.

**GSP-Spec references.** [partly] Recio-Blanco et al. 2023 (A&A 674, A29; Gaia DR3 GSP-Spec) added. The DR4 GSP-Spec paper is not cited yet
(not verified in this session; HANDOFF).

**Table of pre-registered tests (now Table E.1).** [fixed] Added the missing documents: c8543aa/39a891f, 153dd93, 229aee7, b426431, 862617d,
330cfe0, 836a2db, 2c163c3 and the parallel analysis PREREG15–27; an introductory sentence; the "β < C" was a text-extraction artefact of
"β < 0".

**A_puls bins combined without heterogeneity.** [fixed] Sect. 4.3 now gives Q, I² and random-effects intervals: 0.01–0.02 mag Q = 4.4, I² = 0.55,
RE −1.20 (−2.18, −0.22); 0.02–0.03 mag Q = 10.5, I² = 0.81, RE −1.24 (−3.17, +0.69), "the surveys disagree in this bin"; ≥0.03 mag Q = 0.9.

**Parallel analysis not in the repository.** [fixed] `audit/lsp-gc/` now holds its PREREG*.md, PREREG*_FREEZE.txt (SHA-256 and UTC time),
code and results; all freeze hashes match the documents (checked). Its README and Sect. 5 state that it was done in a separate session and
copied afterwards, so the timing rests on the freeze records, not git commits; that the field ANN differences of rounds 18–19 are post hoc;
and that the round-23 β test was written after the ANN metallicity differences were known (not blind).

**Still open.** Catalogue-entry forward model; ANN quality-flag and v4-like-selection reruns of the cluster comparison; DR4 GSP-Spec reference;
DR4 period-search specification; latent-variable regression; human expert audit of the main numbers (recommended by the referee).

---
# Correction in version 4.11 (parallel analysis `lsp-gc/` rounds 30–31): the RVS ANN check is withdrawn

Checked against `lsp-gc/results/round30_results.json` (H57) and `round31_results_F1.json`; PREREG30 frozen 05:57:24Z, PREREG31 06:09:31Z.
- With flag-clean ANN values (`flags_gspspec_ann` without digits 2/3), LSP variables read −0.089 ± 0.026 dex low inside globular clusters
  (346 stars, 54 clusters; pre-registered, predicted no change, prediction failed). The unflagged "no offset" (−0.003 ± 0.043, v4.5–4.10) averaged
  this with +0.23 ± 0.11 from 170 apparently failed ANN fits (ANN T_eff ≈ 900 K too hot; post hoc). Without ω Cen/M54 or with v4-like cuts:
  −0.08 (post hoc).
- Field ANN LSP difference on flag-clean values: −0.055 ± 0.007 (post hoc); minus the within-cluster offset: +0.03 ± 0.03. β on flag-clean ANN
  −0.64 ± 0.08 (pre-registered "survives"), but a constant −0.09 dex offset alone would give β ≈ −0.7, so this is not a confirmation.
- Withdrawn from v4.5–4.10: "RVS ANN shows no within-cluster offset", "argues against a common spectroscopic bias larger than ≈0.065 dex",
  "on the ANN scale the slope is steeper, so the APOGEE bias does not create the association". Rewritten: abstract, Sects. 4.8 (cluster
  subsection), 5 (metallicity scale; amplitude-dependent bias), 6.1, conclusion 3, Appendix F note. RVS metallicities are now described as
  not providing an independent check. Caveats: 54 metal-poor clusters; ANN flag-digit meanings not checked against DR4 documentation.
- `audit/lsp-gc/` updated with rounds 28–31, MANIFEST.md and SHA256SUMS.txt (all non-data files verified).

---
# Addendum for version 4.12 (parallel analysis `lsp-theory/`, PREREG38 and PREREG40)

Verified: all 40 entries of `lsp-theory/FREEZE_MANIFEST.md` — the SHA-256 of each PREREG file now equals the SHA-256 of the same file in its
freeze commit on branch `claude/lsp-theory-prereg` (checked with `git show`), and the commit times precede the result files
(PREREG38 commit a10ea50 06:16:44 UTC, results_n38.json 06:16:52; PREREG40 commit db9dc6a 06:19:34, results_p40.json 06:19:55). Cycle numbers
differ from PREREG numbers by 4 (cycle 34 = PREREG38). PREREG34 is a dust (K−W4) test and is not used in the paper.
- PREREG38 Q1 (untouched Gaia-only stars, no metallicity): log A_LSP rises with peculiar velocity, +0.092 ± 0.009 per 100 km/s (10.2σ; bar 3.52σ
  for 115 tests). Q2 (A_LSP/A_puls, blending-insensitive): +1.6σ, inconclusive.
- PREREG40: LSP presence −0.013 ± 0.013 and LSP dominance +0.005 ± 0.013 per 100 km/s (5,088 stars): no change.
Added as one exploratory paragraph-end in Sect. 6 (caveat on LSP amplitudes): supports a population dependence of LSP amplitude, not of the
catalogue-conditional LSP dominance studied in the paper; kinematics cannot separate metallicity from age and mass. Not added to the
abstract or conclusions.

---
# Response to the adversarial re-review of version 4.11 (Major revision) — changes in version 4.13

We thank the referee. With the time available we made the text changes below; the analyses the referee lists as minimum additional work are not done and are listed, in the referee's order of priority, as open items (also in `HANDOFF.md`).

**Text changes (fixed in v4.13)**
- **4.1 / 5 Heterogeneity first; abstract wording.** The abstract now states that three surveys give negative coefficients whose sizes are heterogeneous and that a common size is not established; the sentence "is associated with measured metallicity in three spectroscopic surveys" is replaced. Conclusion 1 is rewritten in the same way. [fixed]
- **4.2 Post hoc DR19 selection.** The pre-registered random-effects value −0.48 (95% interval −1.20 to +0.25, includes zero) is now the main combined value in the abstract and conclusion 1; the flag-free value −0.38 (−0.73 to −0.02) is labelled as chosen after the effect of the flags was seen, and conclusion 1 states that which DR19 selection is correct cannot be decided from the data. [fixed in text; sensitivity analysis open]
- **5 Occurrence vs classification.** The abstract and conclusion 1 now say that the slopes measure how often an LSP is classified as the dominant period, not how often giants have an LSP. [fixed]
- **4.5 Period-search range.** Sect. 3.2 now states that periods above about 2,000 d are poorly constrained relative to the 66-month time base, that their detection and classification may be unreliable, and that the limit has not been checked against the DR4 specification. [limitation stated; check open]
- **4.7 2,541/2,557.** Sect. 5 now calls the identifier explanation an inference not confirmed star by star. [partly; open]
- **2.4 Catalogue entry.** Sect. 5 adds the direct ASAS-SN count from a parallel analysis (pre-registered there, frozen 04:30:55 UTC before any light curve was analysed; exploratory in the paper): P(LSP-dominated | giant) slope −0.11 ± 0.07 for 4,877 GALAH giants, against −0.65 ± 0.10 from the DR4 classification of the same stars; +0.13 ± 0.08 for giants not in the catalogue; −0.41 ± 0.09 with the period-ratio definition. ASAS-SN recovers 188 of 275 DR4 LSP-dominated stars and calls 187 of 481 non-LSP stars LSP-dominated, which dilutes the slope; the dilution has not been estimated, so the count does not show that the catalogue slope is produced by entry. The inverse-probability-weighted values (−0.64 ± 0.14, −0.41 ± 0.05) rest on an assumption with which the ASAS-SN count is in tension. The text now states explicitly that entry is not resolved. Conclusion 3(i) and the abstract mention the count. [unresolved; limitation stated]
- Also fixed: a garbled clause in the abstract ("on the RVS metallicities themselves" → "and the RVS metallicities themselves").

**Not done in v4.13 (open, in the referee's priority order)**
1. Forward model combining catalogue entry, LSP detection and dominant-period classification (including the dilution estimate for the ASAS-SN count).
2. Probabilistic LSP classification propagated into the regression.
3. Independent test of the amplitude-dependent spectroscopic metallicity bias.
4. Sensitivity analysis of the DR19 flag choice.
5. Re-analysis with an independent temperature indicator (4.4).
6. Numerical and analysis audit by a human expert.

**Items the referee judged resolved or not counted** (R1-4, R1-7, R2-2, R2-6, APOGEE rebuild, title, Table E.1, ANN withdrawal) are unchanged. The other "partly resolved" and "unresolved" items in the referee's tables (R1-1, R1-2, R1-3, R1-5, R1-6, R1-8 to R1-11, R2-1, R2-3 to R2-5, R2-7, R2-8; 4.3 multiple testing; 4.6 cluster luminosity coordinate) are not addressed further in v4.13 and remain as stated in the paper.

---
# Version 4.14: analyses for the adversarial re-review of v4.11 (priorities 2 and 4), extinction maps, corrected ASAS-SN reading

- **Priority 2, probabilistic LSP classification (pre-registered T17, commit 23eb437 before computing).** Periods and amplitudes of all
  Fourier fundamentals perturbed log-normally (20% / 10%), dominant class recomputed, 200 realisations, Rubin combination; a fractional-
  response fit to the class probabilities agrees. APOGEE −0.34 ± 0.13 (labels −0.36 ± 0.11), GALAH −0.27 ± 0.11, DR19 −0.71 ± 0.14
  (flags) / −0.45 ± 0.12 (no flags); a third of the stars change class in ≥5% of realisations. Predicted attenuation >25% did not occur.
  Heterogeneity falls (Q 11.2 → 6.5) but the pre-registered random-effects interval still includes zero (−0.43; −1.02 to +0.16).
  Added to Sect. 4.3 and Table E.1. [partly resolved: measurement noise of the classification propagated; the choice of the Eq. 10 boundary itself is not]
- **Priority 4, DR19 flag sensitivity (pre-registered T18).** flag_bad carries the effect (176 of 185 flagged stars). Against XP, flagged
  stars scatter 1.7 times more (0.18 vs 0.11 dex) → by the pre-registered rule the flags mark unreliable [Fe/H] and the flagged
  (pre-registered) DR19 sample is preferred; the excess is mostly in T_eff > 3,800 K. Replacing the flagged stars' [Fe/H] by
  offset-corrected XP gives −0.63 ± 0.11. Added to Sect. 4.3, conclusion 2, Table E.1. [partly resolved: indicative, because XP is not independent of APOGEE-type spectroscopy]
- **3-D extinction (version-3 review, "awaiting v3.1").** The astronomy channel's test (audit/dustmap3d, pre-registered 92ed919 at 02:51 UTC,
  results 4bc88dd at 03:10) was checked and imported: Edenhofer + Marshall + Planck instead of the GSP-Phot-based map changes β by ≤0.02
  in each sample; no correction or the full dust column change the survey slopes by ≤0.04. One sentence in Sect. 2.2, three references.
  [resolved]
- **Correction to v4.13 (ASAS-SN direct count).** The parallel analysis calibrated the ASAS-SN labels on 756 catalogued stars
  (PREREG12, frozen 07:02:57 UTC): sensitivity 0.50 ± 0.03, false-positive rate 0.23 ± 0.02, so the labels keep only ~9% of a true slope;
  −0.11 is consistent with a true slope of 0 and of −0.4. The v4.13 numbers "188 of 275 / 187 of 481" are replaced by this calibration, and
  the text now says the direct count lacks the power to decide whether entry produces the association; it is not evidence that the
  association disappears. ASAS-SN also calls metal-poor stars LSP more often (~2.5σ). Catalogue entry remains unresolved.

---
# Version 4.15: remaining items of the version-3 review and of the v4.13 open list (pre-registered U1–U8, commit 9a5512e before computing)

- **Independent temperature indicator (open item 5; v3 review 4.4).** Sect. 4.3 adds a paragraph. With (J−Ks)₀ (linear or cubic) or the Gaia XGBoost T_eff (trained on APOGEE, so not fully independent) instead of the survey T_eff, β is essentially unchanged: APOGEE −0.38 ± 0.12 / −0.45 ± 0.17, GALAH −0.32 / −0.08 ± 0.14, DR19 −0.49 / −0.47 (no flags); IVW −0.40 / −0.31 (no flags) and −0.46 / −0.39 (pre-registered DR19). By the pre-registered rule all four combinations are "robust". At fixed M_Ks and [Fe/H], LSP-dominated and other stars differ in T_eff by 6 ± 5 K (APOGEE). [resolved for the temperature confound as far as the available indicators allow]
- **Sign reversal below 3,500 K.** ASPCAP's coolest stars have large AK_TARG (median 0.42 vs 0.25 mag); after dereddening their J−Ks is bluer than that of warmer stars, i.e. the extinction is over-corrected. Stars cool in both ASPCAP and XGBoost give +0.55 ± 0.53 (n = 239), "undecided" by the rule. [cause partly identified; reversal not established]
- **Boundary concentration (T11) per survey.** Only APOGEE loses the slope for stars far from the Eq. 10 boundary (−0.08 ± 0.13); GALAH −0.24 ± 0.12, DR19 −0.42 / −0.70; IVW −0.26 ± 0.07. The any-period occurrence gives −0.27 ± 0.06 combined. The abstract and Sect. 6 now say the boundary dependence is an APOGEE feature. [resolved]
- **Bulge DR4 vs OGLE factor of three.** Applying Eq. 10 to OGLE periods gives −1.05 ± 0.13, applying the OGLE rule to DR4 periods gives −0.30 ± 0.14, so the difference is in the light curves, not the definition. DR4 calls 1,624 stars LSP-dominated that OGLE does not (median OGLE P1 50 d); this matches Mowlavi et al. (2026), who report that Gaia returns the LSP for small-amplitude variables where OGLE lists a shorter period and that periods < 35 d alias. At fixed ΔK the bulge and field slopes have the same sign (bulge −1.20 / −0.43, field −0.67). [resolved]
- **Globular clusters with all member giants as denominator.** 7,517 member giants in 141 clusters: P(listed, score ≥ 3 | giant) rises with [Fe/H] (+0.66, 95% 0.13–1.23), and P(LSP-dominated | giant) has slope +0.32 (−0.19 to +0.83). By the pre-registered rule the cluster association "does not hold" with this denominator; the conditional −1.05 is reproduced and is attributed to catalogue entry. Sect. 4.6 and conclusion 4 updated. [resolved: clusters do not support the field result]
- **XP correction on the wide sample.** On 178,562 stars (has_rv not reproducible; deviation stated) all 18 correction combinations remain negative (−0.11 to −0.50), primary −0.20 ± 0.01. [resolved]
- **2,541 / 2,557.** The two numbers come from two independent cross-match tables (2,702 stars in common; 19 project-only stars with XP, 3 fresh-only with XP). No DR3→DR4 identifier changes; the v4.13 inference was wrong and is replaced. [resolved]
- **XP-less stars and top-1% DFBETA.** 5 of 27 overlap (expected 1.6, p = 0.02); removing both groups gives −0.61 ± 0.13. [resolved, stated]
- **GALAH "70% disappearance".** Raw LSP−non-LSP T_eff difference 49 ± 12 K, 36 K at fixed M_Ks, 20 ± 9 K at fixed M_Ks and [Fe/H]; added. [resolved]
- **Literature.** Corsaro et al. 2017 (A&A 605, A3), Ardern-Arentsen et al. 2025 (MNRAS 537, 1984) and Kushwahaa et al. 2026 (arXiv:2611.26701) checked against the originals and cited; DOIs added for Jönsson 2020, Mészáros 2020, McDonald & Trabucchi 2019, Zhang et al. 2023. The DR4 period-search range (0.00034–0.03 d⁻¹, 33–2,941 d) is confirmed in Mowlavi et al. (2026). [resolved]
- **ASAS-SN dilution.** Already estimated in v4.14 (labels keep ~9% of a true slope); unchanged. [resolved as an estimate; entry itself unresolved]

**Still open after v4.15:** forward model of entry + detection + classification; independent test of the amplitude-dependent spectroscopic bias; Gaia epoch-photometry LSP classification (pre-registered in the parallel analysis, data not yet transferred); cause of the DR19 drop fractions (39.5% vs 5.8%); human expert audit.

---
# Version 4.16: catalogue entry tested directly (pre-registered EP, commit 2b14556 before any light curve was downloaded)
- Gaia DR4 G-band epoch photometry of 10,002 bright cool GALAH giants (members or not), one fixed pre-whitening + Eq. 10 classifier. Calibration on 1,399 members: sensitivity 0.85, false-positive rate 0.076, attenuation 0.78 (pre-registered power requirement met).
- P(LSP-dominated | giant): β = −0.37 ± 0.05 (corrected −0.47 ± 0.06); any LSP −0.43 ± 0.05; non-members only −0.30 ± 0.07; members −0.24 ± 0.10 (catalogue labels −0.23 ± 0.10); catalogue-based P(member & LSP-dom | giant) −0.68 ± 0.08.
- Rule verdict: the association survives without conditioning on catalogue entry; entry steepens the catalogue value but does not create it. Caveats: small-amplitude (≈5 mmag) detections could include colour-dependent instrumental trends; GALAH metallicities, so a spectroscopic bias is not addressed. [resolved for the collider; spectroscopic bias still open]

## Version 5.2 (2026-12-19): remaining priorities 1 and 2 of the final review
- Priority 1 (noise cuts, commit 985db9b, rule R1): two-band (G_RP) confirmation, alias and P≥1500 d cuts, RUWE<1.4: all giants β=−0.52±0.05 (9,322), non-members −0.41±0.08 (5,233) → "survives the noise cuts". Rule R2 (red noise in G) is unchanged; the red-noise FPR after the two-band cut was not simulated. Sect. 6.3, Conclusion 3, Table E.1.
- Priority 2 (EP3, commit 3a1e5a1): 2,893 globular-cluster giants (129 clusters, r>r_h, RUWE<1.4) classified from epoch photometry: β=−0.16 (95% −0.43 to +0.08) grey; clean −0.02 grey; red noise +0.02. Sect. 8.2, Table E.1.
- Deviation: light curves for these two tests were read from the DR4 bulk epoch-photometry parquet files (DataLink returned HTTP 500); identical to DataLink for 10 stars checked (audit/epoch_entry/ep1b_bulk.py).

## Version 5.3 (2026-12-19): final polish (Gemini final check, 9 minor items)
1. Conclusion 3 now also gives the non-member clean slope (−0.41±0.08) and the clean cluster value (−0.02, −0.42 to +0.44).
2. Fig. 4 redrawn with the epoch-photometry noise-cut rows and the cluster per-giant and epoch-photometry intervals (paper/v5/make_fig4_v5.py).
3. Sect. 6.3: non-member clean sample has 986 LSP labels.
4. Sect. 8.2: states that M_RP bins were fixed in the pre-registration.
5. "headline" wording replaced; the −0.39→−0.41 change is the bin-edge choice within the same model (not double counting).
6. Table 1: LSP counts added for The Payne (1,364) and the one-selection rows (1,290; 687; 1,880; 1,789).
7. "Kushwahaa" is the spelling in the arXiv metadata of 2611.26701 (checked); kept.
8. ASAS-SN direct-count files (lsp-entry/) are now in the repository (copied from branch claude/lsp-entry-review-final); caveats removed.
9. Submission build: "Draft" removed from the title page.
