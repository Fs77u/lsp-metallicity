# REQUIRED MANUSCRIPT CHANGES — lsp-metallicity Version 4

Independent final referee, 19 December 2026. Target: `paper/main.tex` on branch `claude/lsp-v4-referee5`
(commit 87acdb8, read-only clone) and `lsp_metallicity_v4_preview.pdf` / `gemini_v4_all_in_one.pdf` in `/mnt/project-files/lsp-v4/`.

This file is written first so that the revision can start immediately. Each item gives (a) the problem with the
evidence, (b) replacement wording to paste, and (c) where an analysis is needed, the steps with data that already exist
in the shared folder. Items are ordered by priority. "Computed" means this referee ran the calculation; everything
else is a reading of the manuscript and code.

Exempted items (not grounds for any requirement here): external ASAS-SN/ZTF/OGLE entry test, GC injection–recovery,
the bulge factor-of-three explanation, 3-D extinction recalculation, anatomy of the 1,076 DR17 stars.

---

## A. Text-only changes (must be done; no analysis needed)

### A1. Title — "weak association" is not the right qualifier
Problem. What is measured is a *conditional* association: P(LSP is the dominant period | star is in the Gaia DR4 LPV
catalogue with score_lpv ≥ 3, M_Ks bin). "Weak" describes a size, but the size is not established (factor of two between
surveys, vanishes at f = 0.5, random-effects interval includes 0 for the pre-registered combination, see B1). The missing
qualifier is *what the association is conditional on*.

Replacement title (recommended):
> Long secondary periods and measured metallicity in Gaia DR4 long-period variables: a catalogue-conditional association not yet separated from selection and classification effects

Shorter alternative:
> Is the long-secondary-period fraction of Galactic red giants metallicity dependent? A catalogue-conditional association in Gaia DR4

### A2. Abstract, Results paragraph — replace in full
Problems. (i) The abstract never says that the association is conditional on catalogue inclusion and on the
dominant-period definition; (ii) the sentence "…which makes the three surveys mutually inconsistent, corresponding to a
mean metallicity difference of only 0.04 dex…" attaches the 0.04 dex to the wrong clause; (iii) the combined values are
common-effect estimates although the surveys are heterogeneous (B1); (iv) "The sign persists when …" lists robustness
checks without saying that several of them are exploratory.

Replacement (paste over the Results paragraph):
> Results. Among Gaia DR4 LPV-catalogue members at fixed absolute K_s magnitude, stars with lower measured metallicity more often have an LSP as their dominant photometric period. The pre-registered APOGEE test gives a logit slope β = −0.36 ± 0.11 dex⁻¹; pre-registered replications give −0.27 ± 0.10 (GALAH DR4) and −0.82 ± 0.13 (SDSS-V DR19 with quality flags; −0.55 ± 0.11 without the flags, a post hoc choice). The three surveys are not consistent with one common value (χ² = 12.2 for two degrees of freedom with the pre-registered DR19 sample); a random-effects combination gives −0.47 with a 95% interval of −1.20 to +0.25, and the flag-free choice gives −0.39 (−0.75 to −0.03). In APOGEE the association corresponds to a mean difference of 0.04 dex between LSP and non-LSP stars. Its size depends on the survey, on the LSP amplitude boundary (the APOGEE slope is −0.09 ± 0.11 when that boundary is halved) and on pulsation amplitude (no association above ∼0.03 mag). Entry into the LPV catalogue itself depends strongly on metallicity (−0.94 ± 0.08 in APOGEE, −0.69 ± 0.06 in GALAH); because entry also depends on variability, which includes the LSP, conditioning on catalogue membership can create or change such a slope, and we have not modelled it. A spectroscopic bias of 0.02–0.04 dex common to variable giants would halve or remove the APOGEE slope. Globular clusters show the same raw sign (−1.05 ± 0.23) but not at fixed pulsation amplitude (+1.00 ± 0.45); the Magellanic Clouds do not show the expected difference. The opposite trend reported with Gaia DR3 metallicities arises from the GSP-Phot scale.

(Numbers −0.47, (−1.20, +0.25), −0.39, (−0.75, −0.03): computed by this referee, DerSimonian–Laird τ² with
Hartung–Knapp–Sidik–Jonkman interval, from the Table 1 values; `analysis/meta_analysis.json`. Re-compute with the
de-duplicated survey values before submission; the flag-free/de-duplicated set gives −0.37 (−0.72, −0.02).)

Abstract, Conclusions paragraph — first sentence replace with:
> Conclusions. The occurrence of an LSP as the dominant period among catalogued LPVs is associated with measured metallicity in three spectroscopic surveys, but the size is not consistent between surveys and the association is defined conditional on catalogue entry and on a dominant-period classification. With the present data it cannot be attributed to LSP incidence among red giants as a whole.

### A3. State the estimand explicitly (new paragraph at the end of Sect. 3.1)
Paste:
> Estimand. β estimates how the log-odds that the dominant DR4 period lies in the Eq. 10 LSP region changes with measured metallicity, among stars that are already in the DR4 LPV catalogue with score_lpv ≥ 3, at fixed M_Ks (or ΔK). This is not the metallicity dependence of LSP occurrence among all red giants of the same luminosity. The two coincide only if (i) catalogue entry does not depend jointly on metallicity and LSP status, and (ii) the probability that an existing LSP is detected and is the largest-amplitude period does not depend on metallicity. Sect. 4.3 shows that entry depends on metallicity and Sect. 4.5 that dominance depends on pulsation amplitude, so neither condition can be assumed. All slopes in this paper, including those of the globular clusters, are of the first, catalogue-conditional kind.

### A4. Sect. 4.2, DFBETA number contradicts the response letter and the audit output
Evidence. Manuscript (Sect. 4.2, main.tex line 122): "Removing the 1% of stars with the largest influence on β (DFBETA)
steepens the full-sample slope to −0.56 ± 0.12". Response letter R2-1: "removing the top 1% gives −0.51 ± 0.12 (audit code;
v3 quoted −0.56 from the project code)". `audit/referee5/results/t_apogee.json`: −0.514 ± 0.123 (N = 2,696).
Replace with:
> Removing the 1% of stars with the largest influence on β (DFBETA) steepens the slope to −0.51 ± 0.12 (−0.56 with the original pipeline's fitting code), so the result is not carried by a few stars.

### A5. Sect. 4.2, "independent re-analysis … 2,724 stars"
Evidence. The 2,724-star build is the version-2 audit build (`audit/REPRODUCIBILITY.md` line 30: β = −0.359 ± 0.114); it was
not rebuilt for version 4 (`audit/referee5/REPORT.md` line 9). The text reads as if it were a version-4 check.
Replace with:
> An earlier independent re-analysis (version-2 audit, fresh DR4 cross-match, 2,724 stars) gave −0.359 ± 0.114. The version-4 refits use a 2,723-star sample rebuilt from the project's own APOGEE×DR4 table because the APOGEE catalogue could not be downloaded; this reproduces the headline value but is not an independent reproduction from the APOGEE data, and is a deviation from the pre-registration.

Also delete the leftover `TODO-T3a` / `TODO-T3-APO` markers in main.tex line 122 or fill them (they are not filled
in the preview PDF text either: the 166/183 explanation is still marked "to be confirmed").

### A6. Sect. 4.3 (T1 cool stars): the word "robust" must be qualified
Evidence. "The combination is −0.49 ± 0.07 for T_eff > 3500 K (6.9σ; pre-registered verdict 'robust')". This is a
common-effect combination of values with χ² = 5.8 (flag-free) or 14.3 (pre-registered DR19). Computed random-effects
intervals: −0.50 (−1.02, +0.02) flag-free; −0.61 (−1.59, +0.38) pre-registered.
Replace "(6.9σ; pre-registered verdict "robust")" with:
> (formally 6.9σ and "robust" by the pre-registered rule, which assumed a common effect; allowing for the between-survey scatter, the 95% interval is −1.02 to +0.02)

### A7. Sect. 4.7 — overclaim "fully accounted for"
Evidence. "the cluster slope is fully accounted for by the larger pulsation amplitudes of metal-rich cluster giants".
The adjusted model is quasi-separated (28% failed bootstraps, verdict "grey") and A_puls is part of the outcome definition
(dominance = A_LSP > A_puls), so adjusting for it does not isolate a physical effect (see C4).
Replace with:
> At fixed pulsation amplitude the cluster slope is no longer negative. Because an LSP is classified as dominant only when its amplitude exceeds the pulsation amplitude, this adjustment conditions on part of the outcome definition, so it shows that the raw cluster slope cannot be taken as support for the field result, not that the cluster slope is explained.

### A8. Sect. 6.3 / Conclusions — bulge and MC wording
- Bulge, 588 common stars: the I- and G-band agreement shows that the photometric band is not the cause of the field/bulge
  difference; it does not support a metallicity effect. The sentence "The bulge gives the same sign" (Conclusion 4)
  must say: "With OGLE dominant periods and with the DR4 classification the bulge gives the same sign for all 4,357 stars, but
  in the 588 stars common to both catalogues the slope of LSP amplitude is consistent with zero at fixed M_Ks and positive at
  fixed ΔK, and the two classifications differ by a factor of three."
- Magellanic Clouds: replace "neither confirm nor refute the Galactic result" with
  "do not show the higher LSP odds expected for the SMC (observed 0.79 ± 0.02 with a common OGLE algorithm, expected about 1.2),
  in the amplitude regime where the Galactic association is found; this is evidence against a metallicity effect of the
  Galactic size at fixed luminosity, unless a mass or star-formation-history difference between the Clouds compensates it."
  The Clouds are the only test that is free of both the Gaia catalogue-entry selection and the field spectroscopy, so the
  manuscript should not soften it.

### A9. Conclusion 1 — drop the common-effect headline
Replace "The combined value, with stars common to two surveys counted once, is β = −0.38 ± 0.06." with:
> The three surveys are not consistent with one common slope (χ² = 12.2 with the pre-registered samples); a random-effects combination gives −0.47 (95% interval −1.20 to +0.25), or −0.37 (−0.72 to −0.02) with the post hoc flag-free DR19 sample.

### A10. Separate pre-registered and exploratory results in one table
Add a table (Appendix or end of Sect. 3.3) with one row per pre-registered test: commit, hypothesis, pass criterion,
outcome (pass / fail / grey / not testable), and the number of tests. At least these outcomes are already in the text:
APOGEE pass (narrow); GALAH pass; DR19 pass; populations pass; GC pass then "grey" with amplitude; GC crowding "fragile";
wide binaries "not testable"; SkyMapper fail; visit test "grey"; quiet-third test "supports a bias"; MC fail;
T1 "robust" (common-effect); within-cluster δ met for metal-rich GCs, missed for all; temperature-matched test grey.
State explicitly that no correction for the number of tests was applied, and that with ~15 pre-registered tests and ~100
reported variants, single 2–3σ results should not be read individually.

### A11. Sect. 4.3 "Pulsation-amplitude bins": the A_puls = 0 group
Add one sentence: "The 20% of stars with A_puls = 0 are LSP stars by construction; including them in any regression
with log A_puls (or an indicator) produces quasi-separation, as in the GC test." (The field T2 results are fine because
they exclude this group; the GC pre-registered model is not.)

### A12. References
The four added references are bibliographically real (Jönsson et al. 2020, AJ 160, 120, doi:10.3847/1538-3881/aba592;
Mészáros et al. 2020, MNRAS 492, 1641, doi:10.1093/mnras/stz3496; McDonald & Trabucchi 2019, MNRAS 484, 4678,
doi:10.1093/mnras/stz324; Zhang, Green & Rix 2023, MNRAS 524, 1855, doi:10.1093/mnras/stad1941) to this referee's
knowledge, but these DOIs are **unverified in this session** (no lookup performed yet); check each DOI resolves before
submission. All 2026 arXiv references (Li & Wang 2612.07955, Kołaczek-Szymański 2612.15654, Skowron 2611.07018, Shariat
2604.09767, Iwanek 2606.05292) post-date this referee's knowledge and are **unverified**; the author must confirm each
exists and says what is attributed to it.

---

## B. Statistical changes (analysis with numbers already in the paper)

### B1. Replace the common-effect combination by a random-effects analysis [computed]
Evidence (`analysis/meta_analysis.json`, from Table 1 values):

| input set | fixed effect | Q (df=2) | I² | τ | DL random effect | HKSJ 95% CI |
|---|---|---|---|---|---|---|
| pre-registered DR19 | −0.435 ± 0.064 | 12.0 | 0.83 | 0.25 | −0.47 ± 0.16 | (−1.20, +0.25) |
| flag-free DR19 (post hoc) | −0.385 ± 0.061 | 3.6 | 0.45 | 0.10 | −0.39 ± 0.08 | (−0.75, −0.03) |
| flag-free, de-duplicated | −0.369 ± 0.063 | 3.3 | 0.39 | 0.09 | −0.37 ± 0.08 | (−0.72, −0.02) |
| T_eff>3500, flag-free | −0.485 ± 0.071 | 5.8 | 0.66 | 0.17 | −0.50 ± 0.12 | (−1.02, +0.02) |
| T_eff>3500, pre-reg DR19 | −0.519 ± 0.075 | 14.3 | 0.86 | 0.33 | −0.61 ± 0.21 | (−1.59, +0.38) |

Note: our fixed-effect value for the pre-registered set is −0.435 ± 0.064 (paper: −0.45 ± 0.07); the paper should state
which survey values (de-duplicated or not) enter its −0.45.
With k = 3 the 95% prediction interval is uninformative (t with 1 df). Required text in Sect. 4.3:
> With three surveys, between-survey heterogeneity cannot be estimated well. The pre-registered combination is heterogeneous (I² ≈ 0.8); a random-effects estimate is −0.47 with a 95% interval (Hartung–Knapp) of −1.20 to +0.25, which includes zero. The common-effect values are given for comparison only. The surveys share the Gaia DR4 catalogue selection and LSP classification, so their errors are not independent and even the random-effects interval is optimistic.

### B2. Uncertainties: inverse-Hessian SEs assume independent stars
All survey SEs are model-based (inverse Hessian, `auditlib/logit.py`). Stars share sky regions (Gaia scanning-law epoch
patterns, extinction, survey fields), which correlates classification errors. Required: refit the three survey slopes with
cluster-robust (sandwich) SEs clustered on HEALPix level-5 pixels (auditlib already supports sandwich covariance) and
report the ratio to the model SE. Data: `lsp-theory/inputs/{apogee_build,h03_sample,galah_lpv,dr19_new_noflag_with_aspcap,lpv_cache_v10}.parquet`;
loader pattern in `lsp-theory/code/switch_test.py` (`load_main`, `load_apogee`).

---

## C. Analyses required for the interpretation (doable with existing data)

### C1. Catalogue entry as a collider — required minimum: a bound and a toy forward model
Problem. Entry into the DR4 LPV catalogue (score_lpv ≥ 3) depends on detected variability. Variability includes the LSP.
So LSP status → entry ← metallicity (β_entry = −0.94 ± 0.08 APOGEE, −0.69 ± 0.06 GALAH). Conditioning on entry opens a path
between metallicity and LSP status even if they are independent in the parent population (collider / Berkson bias).
The sign of the induced association depends on whether metallicity and the LSP contribute to entry as substitutes
(typically a negative induced correlation between "metal-rich" and "LSP" inside the catalogue, i.e. the observed sign)
or interact. The paper cannot rule out that the whole slope is created this way. Details and a worked simulation:
`SELECTION_BIAS_ANALYSIS.md`.

Required steps (data exist):
1. Parent sample: `lsp-entry/data/galah_raw.parquet` with the cuts of `audit/referee5/x_galah_entry.py`
   (10,487 bright cool giants; 10,194 after the ellipsoidal removal in lsp-entry PREREG1).
2. Report P(entry | [Fe/H], M_Ks) and, among entrants, P(LSP dominant | [Fe/H], M_Ks).
3. Worst-case (Manski) bounds on the parent-population slope: assign non-entrants LSP = 0 and LSP = 1 by [Fe/H] bin and
   refit. If the bounds include β = 0 (they will unless the entry fraction is high), say so in Sect. 5.
4. Forward toy model (see SELECTION_BIAS_ANALYSIS.md): LSP incidence independent of [Fe/H]; entry probability a
   function of total variability σ_G, which includes the LSP amplitude; amplitude–metallicity relations from the paper
   (d log A_puls/d[Fe/H] ≈ −0.18, d log A_LSP/d[Fe/H] ≈ −0.1 to −0.3). Report the β it produces inside the catalogue.
5. The parallel exploratory analysis (`lsp-entry/RESULTS.md`, PREREG1, not in v4) found that inverse-probability weighting
   at fixed σ_G gives −0.64 ± 0.14. If it is cited, it must be stated that IPW assumes LSP status is independent of entry
   *given σ_G*, which is exactly the assumption the collider argument questions (σ_G contains the LSP), so IPW on σ_G does
   not remove the collider path; it is exploratory.

### C2. Classification boundary: separate occurrence, amplitude and dominance
Problem. Eq. 10 is an amplitude *upper* limit for a long period (A < 1e-7 P^2.5, A < 0.35; `auditlib/lspclass.py`). Halving
it removes stars whose long-period signal has a *large* amplitude for its period. Most of the APOGEE signal sits at
0.5–1 × boundary, i.e. in the largest-amplitude LSPs. Metal-poor field giants have larger LSP amplitudes
(d[Fe/H]/d log A_LSP = −0.10 to −0.30 among LSP stars) and larger pulsation amplitudes. A shift of the amplitude
distribution with metallicity, at constant occurrence, therefore changes (i) whether the long period stays below the
boundary and (ii) whether it beats the pulsation amplitude. The outcome measures relative dominance and amplitude, not
occurrence.

Required steps (data: same five parquet files as B2):
1. β(f) for f = 0.3, 0.4, …, 2.0 per survey, plotted (Fig. 4 shows only f = 0.5).
2. Hurdle decomposition, per survey, at fixed M_Ks:
   (a) occurrence: P(any published period in the LSP region) (the "any-period" definition; already −0.31 ± 0.12 in APOGEE);
   (b) amplitude: regression of log A_LSP on [Fe/H] among stars with an LSP;
   (c) dominance: P(A_LSP > A_puls | LSP present, A_puls > 0) on [Fe/H] with log A_puls.
   Report which part carries β. If (a) is flat or weak and (c) carries the slope, the title must say "dominance", not
   "incidence/occurrence".
3. Classification uncertainty: propagate by refitting with the LSP label drawn from P(LSP | Fourier amplitude errors) or,
   minimally, by excluding stars within ±20% of the boundary and reporting β.

### C3. ΔK coupling
Problem. ΔK = M_Ks + 6.92 + 0.62 [M/H] puts the measured metallicity into the luminosity coordinate; metallicity errors
enter both the bin assignment and the covariate, which biases β in either direction depending on the shape of P(LSP | ΔK).
Required steps:
1. Simulation on each survey: generate y from the fitted model with β = 0 in true ΔK, take observed [Fe/H] as true, add
   errors of 0.05, 0.1 and 0.2 dex, recompute ΔK from the noisy value, refit in ΔK bins; report the spurious β.
2. Primary results in M_Ks (pre-registered for APOGEE); ΔK only as a check with metallicity from a second scale (the paper
   already does this once: −0.53 vs −0.50).
3. Tip slopes −0.4, −0.62, −0.8 and bin widths 0.15, 0.25, 0.5 mag in a single table.
4. Explain in Sect. 6.3 that the field/bulge sign difference at fixed ΔK (−0.3 vs +0.24) may be a coupling artefact,
   because at fixed ΔK the [M/H] coefficient also absorbs 0.62 × (luminosity dependence of the outcome).

### C4. Pulsation-amplitude adjustment
Problem. Dominance is defined by A_LSP > A_puls. A_puls is therefore part of the outcome definition and also plausibly
a consequence of metallicity (mediator), so the A_puls-adjusted coefficient is neither a total nor a direct effect.
The opposite responses of field (−0.45 → −0.69) and clusters (−0.99 → +1.00) follow if d log A_puls/d[Fe/H] has opposite
signs in the two samples (field −0.07 to −0.36, clusters +0.61), which the paper reports: adjusting for a variable that is
correlated with metallicity in opposite directions moves β in opposite directions. Required text in Sect. 4.7: say this;
drop the interpretation of the adjusted coefficient as physical; present the C2 hurdle decomposition instead.

---

## E. Results already computed by this referee (for use in the revision)
Scripts: `analysis/code/surveys.py`, `selection.py`, `meta.py`; outputs `analysis/*.json`. The revision can quote these
after re-running them in the repository (they read the shared tables and use `audit/auditlib`).
- Reproduction of Table 1: APOGEE −0.359 ± 0.115, GALAH −0.273 ± 0.102, DR19 flag-free −0.548 ± 0.105, DR19 flag-passing
  (rebuilt) −0.798 ± 0.127. Eq. 10 relabelling agrees with published labels for 100% of stars.
- β(f) (C2.1): APOGEE +0.05/−0.09/−0.20/−0.36/−0.40/−0.45 at f = 0.3/0.5/0.7/1.0/1.5/2.0; GALAH −0.17/−0.22/−0.27/−0.27/−0.25/−0.23;
  DR19 flag-free −0.32/−0.48/−0.53/−0.55/−0.50/−0.42. Only APOGEE depends strongly on f.
- Hurdle (C2.2): occurrence (any LSP-region period) APOGEE −0.31 ± 0.12, GALAH −0.15 ± 0.11, DR19 −0.37 ± 0.11;
  occurrence with A_LSP ≥ 0.01 mag −0.50, −0.24, −0.84; d log A_LSP/d[Fe/H] −0.157, −0.050, −0.293; dominance given LSP
  and A_puls > 0: −0.33 ± 0.19, −0.35 ± 0.17, −0.80 ± 0.18. Suggested text for Sect. 4.3:
  > Splitting the outcome, the occurrence of any published period in the LSP region depends more weakly on metallicity than the dominant-period classification (−0.31, −0.15 and −0.37 in APOGEE, GALAH and DR19), whereas large LSPs (A ≥ 0.01 mag) depend more strongly (−0.50, −0.24, −0.84). Among LSP stars, the LSP amplitude decreases with metallicity by −0.16, −0.05 and −0.29 dex per dex, in the same order as the survey slopes. Much of the association therefore concerns the amplitude of LSPs, and with it their dominance, rather than their occurrence.
- Boundary proximity (C2.3): excluding APOGEE LSP-dominant stars with 0.5–1 × the boundary (166 stars) gives −0.24 ± 0.12.
- Cluster-robust SEs (B2): ratio to model SE 1.04, 0.96, 1.09, 0.97 (10° cells). Suggested text: "Standard errors clustered
  on 10° sky cells differ from the model-based ones by less than 10%."
- ΔK coupling (C3.1): spurious |β| ≤ 0.03 for 0.05–0.2 dex metallicity errors in all three surveys. Suggested text:
  > Because ΔK contains the measured metallicity, we simulated outcomes that depend only on the true ΔK and added metallicity errors of 0.05–0.2 dex; the refitted slopes in ΔK bins are within ±0.03 of zero, so the shared errors do not produce the observed slopes. Tip slopes of −0.4 to −0.8 mag dex⁻¹ give −0.42 to −0.46 (APOGEE), −0.30 to −0.38 (GALAH) and −0.54 to −0.55 (DR19).
- Entry (C1): GALAH parent 10,487 giants, entry fraction 15.0%, β_entry −0.69 ± 0.06, worst-case bounds on the parent-population
  slope −0.72 to +0.37; toy forward model with no intrinsic dependence gives −0.29 to +0.60 (SELECTION_BIAS_ANALYSIS.md §3.2).
- Random effects (B1): table above.

## D. Minimum to move from MAJOR REVISION to MINOR REVISION
1. A1–A12 text changes.
2. B1 random-effects analysis in the text and abstract.
3. C2 hurdle decomposition (occurrence vs dominance) on the three surveys.
4. C1 steps 2–4 (entry rates, Manski bounds, toy forward model) — a short subsection that states how large a slope
   entry selection can produce with the measured amplitude–metallicity relations.
5. C3 step 1 (ΔK error simulation).
None of these needs new downloads; all inputs are in `/mnt/project-files/lsp-theory/inputs/` and `/mnt/project-files/lsp-entry/data/`.
