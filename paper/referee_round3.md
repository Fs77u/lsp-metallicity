# Response to the two external referee reports of 2026-12-19 (both "reject", both written against version 1)

Version 3 of the manuscript answers both reports. Each new test was pre-registered before its numbers were computed:
`audit/referee3/PREREGISTRATION.md` (153dd93), `audit/referee3b/PREREGISTRATION.md` (862617d), `audit/kepler_dnu/` (229aee7),
`audit/bulge_band/` (b426431) and `audit/epoch_gspspec/`. Results are in the `REPORT.md` of each directory.
Status labels: **[v2]** already addressed in version 2; **[fixed]** valid, changed in v3; **[new test]** valid, answered by a new
analysis; **[partly]** partly valid; **[disagree]** factually incorrect or not applicable, with the reason; **[open]** valid but not
resolved.

## First report

**1. Spectroscopic/XP variability bias.** [v2 + new test] Version 2 added two independent spectroscopic replications (GALAH DR4 and
SDSS-V DR19; combined β = −0.39 ± 0.06), temperature-matched comparisons and within-cluster tests. It also states that a bias common to
all surveys of 0.02–0.04 dex would halve or remove the signal. v3 removes one argument against such a bias (see point 4). The bias
remains the main open issue; the paper says so in the abstract and conclusions.

**2. Magellanic Clouds and the bulge I/G sign flip.** [fixed] The MC tension is reported as a tension (Appendix C; pre-registered test,
OR 0.78 ± 0.12 and 0.79 ± 0.02 against an expected 1.18). The bulge flip comes from how luminosity was controlled, not from the band:
OGLE +0.24 was measured at fixed ΔK and Gaia −0.22 at fixed M_K. At fixed M_K, OGLE gives −0.14 ± 0.02, the same sign as Gaia. On the
same 588 stars the I and G slopes agree (`audit/bulge_band`). The Discussion and Appendix C now say this. Depth smearing (σ = 0.2–0.5 mag) gives OR 0.96–0.99, not the observed 0.71, so depth does not explain the SMC deficit (`audit/referee4`).

**3. [Fe/H]/[C/O]/Teff/mass degeneracy.** [v2] This is stated as a limitation in the abstract, Sect. 4.3 and Sect. 5.

**4. Berkson bias of amplitude cuts.** [new test — referee right] A null simulation with no metallicity dependence reproduces the
whole slope at A < 0.02 mag (null mean −0.53 vs observed −0.48 ± 0.11). At 0.03–0.05 mag a residual of −0.3 to −0.5 remains. The
"steeper among quiet stars" argument has been withdrawn wherever it appeared (Sects. 4.2, 4.3, 5 and the conclusions).

**5. Eq. 10, scan-law aliases, emulator.** [v2 + new test] v2 reports the sensitivity to the boundary (f = 0.5 gives −0.27 ± 0.06 combined)
and an alternative period-ratio definition (−0.39 ± 0.15). Removing stars whose dominant period lies near 1 yr, 1/2 yr, 1/3 yr or
multiples of 62.97 d gives −0.36 ± 0.07. v2 also states that the emulator is used only for the direction of the correction.

**6. Globular clusters.** [new test, fixed]
- The score-1 sign flip comes from score-1 members with no period at all. They are non-LSP by construction and more common at low
  [Fe/H]; score-1 stars with a period behave like the rest.
- Excluding ω Cen, M54, NGC 6388, NGC 6441 and Terzan 5 gives −0.94 ± 0.25. ΔK bins give −1.06 ± 0.24.
- Beyond 2 half-light radii only 121 stars remain, and β = −0.59 ± 0.48. By our pre-registered rule the cluster result is therefore
  "fragile", and the paper says so.
- The Fig. 5 count discrepancy (387/97 vs 394/101) was real: the binning dropped seven stars in four clusters with [Fe/H] > −0.3. The
  figure is fixed; the regression always used all 394.

**7. Fixed M_Ks vs ΔK.** [new test] The combined slope is −0.41 (M_Ks), −0.42 to −0.46 (ΔK with tip slopes −0.4 to −0.8), −0.42 (M_bol)
and −0.39 (spline). With ΔK computed from XP metallicities, so that the bin variable and the covariate do not share errors: −0.53 ± 0.13.
Replacing the GSP-Phot-based extinction by Edenhofer+2024 (≤2 kpc), Marshall+2006 (inner plane) and Planck with a dust layer elsewhere changes β by ≤0.02 (combined −0.392 → −0.385, XP −0.441 → −0.438); brackets A_K = 0 to full column give −0.374 to −0.378 (`audit/dustmap3d`, pre-registered 92ed919).

**8. Parallax steepening, SIMEX, Kepler, pre-registration record, binaries.**
- [fixed] The steepening with stricter parallax cuts is selection, not dilution: degrading the parallax noise reproduces 5% of the
  change. The "dilution" sentence is corrected.
- SIMEX: attenuation is < 0.01 at 0.05 dex error and about 10% at 0.10 dex.
- [fixed] Kepler: with a Δν-based mass the mass has no effect, and the −2.9 appears only when ASPCAP Teff is added (VIF ≤ 2.1).
  The test is now described as not diagnostic.
- All pre-registration commits are listed in the Sect. 3 footnote.
- Binaries: v3 cites the Betelgeuse companion (Goldberg+2024; Howell+2025, 1.5σ) and Moe & Kratter (2021). It states that a mixed
  population is not excluded.

**9. Pawlak et al. (2024) spectroscopic C/O.** [partly] That paper did compare APOGEE/GALAH/RAVE abundances and reported a C/O
difference. v3 says so and notes that the comparison is consistent with our [Fe/H]–[C/O] degeneracy. We did not repeat it, because it
was not made at fixed luminosity. (The bibliography key was mislabelled 2023; corrected.)

**10. LLM-led analysis, null tests.** [partly] The AI division of labour is disclosed in full. v3 adds pre-registered null simulations
(R2) and independent re-implementations (`audit/auditlib`), which reproduce the headline to four decimals. Human expert verification
cannot be supplied by us; it is what peer review is for.

**11. Missed references.** All 18 exist.
- Content matches for McDonald & Trabucchi 2019, Pawlak 2024, Corsaro 2017, Zhang+2023, Jönsson 2020, Mészáros 2020, Ahmad 2023,
  Goldberg 2024, Howell 2025, Skowron & Soszyński 2026 and Planquart 2026.
- Mismatches:
  - "Trabucchi et al. 2022" is Trabucchi & Mowlavi 2022, about the period–age relation.
  - Kiss+2006 concerns red supergiants.
  - Schultheis+2020 concerns Galactic Centre M giants; the "ASPCAP failure at [Fe/H] ≈ −2.17" is not in its abstract.
  - In Takayama 2023, 1.5% and 2.3% are fractions of stars, not amplitudes.
- Cited in v3: Skowron & Soszyński 2026, Goldberg 2024, Howell 2025, Jönsson 2020 (context) and Pawlak 2024 (C/O).

## Second report

**1. Paired XP vs APOGEE; 166 stars without XP.** [new test — referee right]
- Paired bootstrap on the same stars: XP − APOGEE = −0.17 ± 0.05 (3.3σ). "Consistent at 1σ" is withdrawn. The difference matches the
  known XP offset for LSP stars, which is why the headline uses spectroscopic metallicities.
- The stars without XP (183 in our re-analysis) give β = +0.91 ± 0.46. They do not differ in Teff, J−K, M_Ks, A_K, score, |b|,
  telescope or LSP fraction. A slope this positive occurs in 0.8% of random subsets of the same size, and the cause is unknown.
  This is now stated in Sect. 4.2.
- Influence: removing the top 1% |DFBETA| steepens β to −0.56 ± 0.12.

**2. Globular clusters with [Fe/H] ≤ −1.5.** [fixed]
- δ = −0.06 ± 0.07 (74 stars, 15 clusters). It was computed for v1 but not reported; it is now reported.
- Amplitude slopes in these clusters are positive (+0.66 ± 0.30 LSP, +0.56 ± 0.23 non-LSP).
- The XP-vs-Harris slope is 0.91 here (0.57 above −1.5), so the XP scale does not collapse.
- The cluster incidence test uses Harris [Fe/H] and is unaffected. A separate RGB/AGB split was not possible: almost all cluster LPVs
  are below the tip.

**3. Visit test sign logic and phase sampling.** [new test] The mean LSP-phase brightness at the visits is −0.001 ± 0.001 mag, so
neither flux limits nor visit timing favour bright phases. The implied bias is about 1e−4 dex. Visit spans cover a median 15% of the
LSP cycle. The 411 stars whose visits span more than half a cycle give β = −0.75 ± 0.33. Re-running ASPCAP on the visit spectra is
beyond our means; the paper states that the test uses our own model.

**4. Carbon stars; score_lpv.** [partly]
- All three survey samples already excluded [C/Fe] − [O/Fe] > 0.2. v3 now says so.
- Removing DR4 C-rich stars and C/O > 0.8 as well changes the combined β from −0.411 to −0.406. No cluster LPV is C-rich.
- By score (field, combined): score 3 −0.43 ± 0.08, score 4 −0.27 ± 0.11; APOGEE score 2 −0.72 ± 0.17, score 1 with a period
  −0.40 ± 0.20. There is no monotonic slide in the field.
- In clusters: score 3 −1.17 ± 0.25, score 2 −0.07 ± 0.37; score 4 (38 stars) is unconstrained. We did not verify the referee's
  description of the score definition in terms of BP detections.

**5. Mass sensitivity; MC depth; bulge.**
- [fixed] v3 states that the MC mass slope is per dex in mass and that a 20% mass difference matches the Galactic effect per dex, so
  mass differences could absorb part of it. It also states that the masses are period-based and may share systematics with LSP
  detection. "Nearly coeval bulge" is replaced by "old, narrower age range".
- The bulge dominant-period slope is now given (−0.32 ± 0.09 with DR4 Eq. 10; −0.94 ± 0.14 with OGLE periods), and blending of XP in
  the bulge is stated as uncorrected.
- [new test] MC depth smearing does not reproduce the SMC deficit (OR 0.96–0.99 vs 0.71). A2/A1 injection–recovery with real OGLE epochs: Ricean bias and undetected harmonics give +0.013 ± 0.007 against the observed +0.090 ± 0.016, so they do not create the difference, but the difference is confined to stars above 0.04 mag and vanishes with log A1 as a covariate; Appendix C now calls it exploratory (`audit/referee4`, pre-registered 330cfe0).

**6. Inconsistencies.** [fixed]
- Fig. 2 has been redrawn: the internal label is replaced, and a panel of offset vs J−Ks is added (slope +0.01 ± 0.01).
- Fig. 1 dip: only 1.5% of stars with XP < −1 have APOGEE > −0.7, so catastrophic XP outliers are not the cause in the APOGEE overlap.
  The caption already attributes the dip to the luminosity mix.
- Fig. 5 counts: fixed.
- Fig. 7c is now described as not diagnostic.
- Table 1: the referee is right. Centring at medians shifted the mean difference by −0.018 dex. With mean centring the row is
  −0.37 ± 0.12 (and −0.19 ± 0.12 with Δ0 = 0.02).
- Appendix B: the LPV gradient is flatter than that of open clusters; the test is labelled unusable.
- Sect. 6: the astrometry result now has its injection recovery and a repository pointer; the mid-IR claim has numbers
  (interaction −0.008 ± 0.019); the unquantified claims on convective noise and phase coherence are deleted.
- The Fig. 3 GSP-Spec positive bin (+1.06 ± 0.36) is now stated.

**7. 1D MLT, binaries, DR4 products.**
- [fixed] v3 says that the eddy-viscosity damping shows the 1D treatment is poorly suited, and that the 1D failure does not point to
  any particular alternative.
- [partly] Moe & Kratter (2021) is cited for the metal-poor preference of substellar companions.
- [disagree, partly] DR4 provides epoch GSP-Spec only for Cepheids and RR Lyrae (DR4 documentation Sect. 16.4.8; `ap_rvs_epoch`,
  9,776 sources). None of our LSP stars has it.
- TGE is a two-dimensional total-extinction map and cannot replace a distance-resolved map. The Edenhofer+2024 map reaches only
  1.25–2 kpc, where none of the APOGEE sample lies. The independent-map test (`audit/dustmap3d`) changes β by ≤0.02 (≤0.3σ).

**8. Additional references.** All 13 exist.
- Content matches for Ardern-Arentsen+2025, Gaia DR4 AP validation (arXiv:2612.04247; the abstract does not mention epoch GSP-Spec
  for variables or TGE), Roulston & Green 2026 (the specific GC counts and the 22.8% are not in the abstract; unverified),
  Kushwahaa+2026, Ye+2025 (A&A 697, A107), Srivastava+2026 (A&A 714, A59), Moe & Kratter (claim confirmed), Percy & Shenoy 2023,
  Rosales-Guzmán+2024, Ahmad+2025 (already cited), Zucker+2025 (southern plane only, 239° < l < 6°) and Andrae+2023 (the −0.05 dex and
  3,107–6,867 K statements are not in the abstract; unverified).
- Mismatch: arXiv:2612.11312 is Li & Wang, "Low-mass recipients, not massive white dwarfs, drive disk extrinsic carbon stars", not the
  title given.
- Cited in v3: Moe & Kratter 2021, Rosales-Guzmán+2024.

## What remains open
- A spectroscopic bias common to all surveys at 0.02–0.04 dex.
- The unexplained positive slope of the stars without XP.
- The fragile globular-cluster confirmation.
- The temperature and C/O degeneracies.
- The Magellanic tension.
