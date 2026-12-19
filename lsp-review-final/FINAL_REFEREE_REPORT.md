# FINAL REFEREE REPORT — "Long secondary periods and metallicity in Galactic red giants: a weak association not yet separated from selection effects" (Version 4, 19 December 2026)

Independent final referee. I did not take part in writing any version and I do not defend earlier analyses.

**Material examined.** `gemini_v4_all_in_one.pdf`, `lsp_metallicity_v4_preview.pdf`, `response_to_referees_v4.md`,
`rereview_request_v4.md`, `HANDOFF.md` (all in `/mnt/project-files/lsp-v4/`); the first v4 re-review (user message,
04:39 UTC); the repository branch `claude/lsp-v4-referee5` (cloned read-only; head 87acdb8, 04:46 UTC), in particular
`paper/main.tex`, `audit/auditlib/`, `audit/referee5/` and its results.

**What I computed** (scripts in `analysis/code/`, results in `analysis/*.json`; all with the repository's own fitting code
on the shared input tables): reproduction of the four Table 1 survey slopes; random-effects meta-analysis; β as a function
of the Eq. 10 boundary factor; a hurdle decomposition (occurrence / amplitude / dominance); cluster-robust SEs; a ΔK
measurement-error simulation and tip-slope/bin-width sensitivity; entry rates and worst-case bounds in the GALAH parent
sample; a toy forward model of catalogue entry. Everything else below is from reading. I did not re-run the wide XP
sample, the bulge, the Magellanic Clouds or the globular clusters (no tables for them in the shared folder), and I could
not verify references online (Crossref and arXiv API hosts are not reachable from this session).

Companion files: RESPONSE_LETTER_AUDIT.md (item-by-item), STATISTICAL_CONSISTENCY_REPORT.md, SELECTION_BIAS_ANALYSIS.md,
REQUIRED_MANUSCRIPT_CHANGES.md (replacement text and analysis steps).

---

## Verdict: MAJOR REVISION

…closer to reject than to minor. The preliminary assessment (major revision; "the central observational association is
worth reporting, but the data do not establish an intrinsic metallicity dependence") is correct in outcome but too generous
in one respect: the paper still describes what it measures as LSP *incidence* or *occurrence*, and my re-analysis shows that
the measured quantity is to a large extent the *amplitude dominance* of the LSP inside a metallicity-selected catalogue.
I would move to REJECT if the authors keep "incidence/occurrence" language and the common-effect headline after the hurdle
decomposition and random-effects analysis below are done. I do not move to REJECT now because (a) the sign of the
catalogue-conditional dominance association is reproduced in three surveys with independent stars, (b) it survives
cluster-robust errors and the ΔK coupling test, and (c) the version-4 text is largely honest about its limits; the defects are
fixable with data already in hand.

## 1. Response letter (summary of RESPONSE_LETTER_AUDIT.md)
Most responses are resolved or honestly marked open. Incorrect or contradicted: the DFBETA number (letter −0.51 ± 0.12, which
matches `t_apogee.json` −0.514 ± 0.123; manuscript Sect. 4.2 −0.56 ± 0.12); the pre-registered combination −0.45 ± 0.07 is not
reproducible from Table 1 inputs (I get −0.43 to −0.44 ± 0.064–0.066); "fixed" is claimed for the title although the title
omits the conditioning the letter itself calls the most serious problem; TODO markers remain in `main.tex` line 122.
Partly resolved with new overstatements: GC "fully accounted for" (Sect. 4.7); bulge "same sign" (Concl. 4) without the 588-star
null/reversal; MC "neither confirm nor refute" although the common-algorithm ratio is 6.9σ below the expectation.

## 2. Catalogue-entry selection (highest priority)
- The paper estimates θ_cat = d logit P(LSP dominant | DR4 LPV entry, score ≥ 3, M_Ks)/d[Fe/H]; its Aims and Conclusions speak of
  θ_pop (incidence among red giants). These differ unless entry is independent of LSP status given [Fe/H] — which cannot hold,
  since an LSP adds variability and entry is a function of variability — or entry is independent of [Fe/H], which the paper
  shows is false (−0.94 ± 0.08; −0.69 ± 0.06, reproduced by me from the GALAH parent table).
- Computed: only 15.0% of the 10,487 GALAH parent giants are catalogue members; worst-case bounds on the parent slope are
  −0.72 to +0.37. θ_pop is not identified by these data.
- Computed toy forward model with **no** metallicity dependence of LSP occurrence: the paper's estimand comes out between −0.29
  and +0.60 for plausible amplitude–metallicity relations and entry functions; a pure collider (no amplitude–metallicity
  relation) gives ≈ 0 and cannot reproduce the observed entry slope. Selection can change the sign of the slope in either
  direction. So entry selection is not proven to create the observed slope, but the observed slope lies inside what selection
  plus the dominance definition produce without any physical dependence.
- The abstract now names the issue, but the title and the Conclusions paragraph of the abstract are not cautious enough.

## 3. LSP classification boundary
- Eq. 10 is an amplitude *upper* limit for a long period. Computed β(f): APOGEE +0.05 (f = 0.3), −0.09 (0.5), −0.20 (0.7),
  −0.36 (1.0), −0.45 (2.0) — monotonic; GALAH −0.17 → −0.27 and DR19 −0.32 → −0.55 over the same range, i.e. much less
  sensitive. In APOGEE, 166 LSP-dominant stars (6%) at 0.5–1 × boundary, slightly more metal-poor, carry a third of the slope.
- Computed hurdle decomposition: occurrence of any period in the LSP region gives weaker slopes than dominance in every survey
  (APOGEE −0.31, GALAH −0.15 [1.4σ], DR19 −0.37); occurrence above a fixed 0.01-mag amplitude floor gives *steeper* slopes
  (−0.50, −0.24, −0.84). Among stars with an LSP, log A_LSP decreases with [Fe/H] by −0.16, −0.05, −0.29 dex/dex. The survey
  slopes are ordered like these amplitude slopes. The criterion measures dominance and amplitude more than occurrence.
- Alternative period-ratio definitions (paper: −0.39 ± 0.15 APOGEE) also condition on a pulsation period being detected and
  do not remove the amplitude dependence.
- Required: the hurdle model (occurrence, amplitude, detectability, dominance) on all three surveys, and propagation of
  classification uncertainty near the boundary (REQUIRED C2).

## 4. Survey heterogeneity and combination
- Computed random effects (DL + HKSJ): pre-registered set −0.47, 95% CI (−1.20, +0.25), I² = 0.83; flag-free (post hoc)
  −0.39 (−0.75, −0.03); flag-free de-duplicated −0.37 (−0.72, −0.02); T_eff > 3500 K flag-free −0.50 (−1.02, +0.02).
- A common-effect inverse-variance estimate is not defensible for the pre-registered set. With k = 3 no useful prediction
  interval exists. Shared Gaia catalogue selection and classification make the systematic errors of the three surveys
  correlated, so random-effects intervals are still optimistic. Duplicate handling is correct.
- The pooled coefficient must not be presented as a robust physical effect; the pre-registered random-effects value should
  be the headline, with the post hoc value as a sensitivity result.

## 5. Metallicity–luminosity coupling
- Computed: when LSP probability depends only on true ΔK, adding 0.05–0.2 dex errors to [Fe/H] and recomputing ΔK produces
  spurious |β| ≤ 0.03 in all three surveys. Coupling through shared errors does not explain the field slope.
- Computed: tip slopes −0.4/−0.62/−0.8 give APOGEE −0.42/−0.45/−0.46, GALAH −0.30/−0.35/−0.38, DR19 −0.55/−0.54/−0.55,
  against −0.36/−0.27/−0.55 in M_Ks; bin widths 0.15–0.5 mag change β by < 0.015.
- Not tested: fixed L_bol, latent-variable regression, the bulge. The field/bulge discrepancy at fixed ΔK remains unexplained.

## 6. Pulsation-amplitude confounding
Adjusting for log A_puls conditions on part of the outcome definition (Y = 1 iff A_LSP > A_puls) and on a likely mediator; the
adjusted coefficient is not a physical effect. The opposite field (−0.45 → −0.69) and cluster (−0.99 → +1.00) responses follow
from the opposite signs of d log A_puls/d[Fe/H] in the two samples (−0.07 to −0.36 vs +0.61). This both removes the clusters
as support (correctly stated in v4) and means the cluster result cannot be called "fully accounted for".

## 7. Bulge and Magellanic Clouds
- Bulge (588 common stars): band agreement shows the band is not the cause; the slope is null at fixed M_Ks and positive at fixed
  ΔK. This does not support the field sign. The full-bulge DR4/OGLE disagreement (exempted) means the bulge value is
  classification-dependent.
- MC: expected SMC/LMC ≈ 1.18, observed 0.79 ± 0.02 (common algorithm), 0.95 ± 0.12 amplitude-adjusted. The only
  catalogue-entry-free and spectroscopy-free test does not show the effect. Justified conclusion: "the Clouds do not show an
  effect of the Galactic size", not "neither confirm nor refute".

## 8. Statistical methodology
Logit implementation correct and diagnostics reported; reproduction exact. Cluster-robust SEs (10° cells) change SEs by
−4% to +9%. Separation handled in GC (stated); complete separation when both amplitudes enter (demonstrates the deterministic
outcome). No multiple-testing treatment across ~15 pre-registered tests and ~100 variants; post hoc headline (flag-free DR19);
informative missingness (DR19 flags, catalogue non-entry). Metallicity errors handled by SIMEX in the regression but not
propagated into ΔK in the wide sample (shown here to be minor in the spectroscopic samples).

## 9. APOGEE reconstruction
Computed: the 2,723-star table reproduces −0.3592 ± 0.1145 exactly. This establishes computational reproducibility from the
project's own APOGEE×DR4 join; it is a deviation from the pre-registration, not an independent reproduction from APOGEE data.
The 2,724-star "independent re-analysis" cited in Sect. 4.2 is the version-2 audit build and was not re-run for v4.

## 10. Title and abstract
"Weak association" is not justified as stated: it names a size (odds factor ≈1.5 per dex, 0.04 dex mean difference) that is not
established (factor of two between surveys; vanishes at f = 0.5 in APOGEE; random-effects interval includes zero for the
pre-registered set), and it omits the two conditions that define the quantity. Recommended title:
"Long secondary periods and measured metallicity in Gaia DR4 long-period variables: a catalogue-conditional association not yet
separated from selection and classification effects". Full replacement abstract text in REQUIRED_MANUSCRIPT_CHANGES.md A2.

## 11. Literature
I introduce no external references in this report. The four references added in v4 (Jönsson et al. 2020; Mészáros et al. 2020;
McDonald & Trabucchi 2019; Zhang, Green & Rix 2023) and all 2026 arXiv citations are **unverified** by me: online lookup hosts
were blocked in this session. DOIs listed in REQUIRED A12 are from memory and must be checked.

## 12. Deliverables
FINAL_REFEREE_REPORT.md, RESPONSE_LETTER_AUDIT.md, STATISTICAL_CONSISTENCY_REPORT.md, SELECTION_BIAS_ANALYSIS.md,
REQUIRED_MANUSCRIPT_CHANGES.md, plus SUMMARY_ja.md and `analysis/`.

## 13. Minimum to move one level (MAJOR → MINOR)
1. Text changes A1–A12 of REQUIRED_MANUSCRIPT_CHANGES.md (estimand, title, abstract, DFBETA, GC/bulge/MC wording,
   pre-registration table).
2. Random-effects combination as the headline; post hoc and common-effect values as sensitivity results.
3. Hurdle decomposition (occurrence / amplitude / dominance) in all three surveys, and the full β(f) curve. If occurrence is
   flat, re-frame the paper around LSP amplitude/dominance.
4. Entry: parent-sample entry rates, worst-case bounds and a forward model fitted to the measured amplitude distributions and
   entry rates, stating the range of slopes it produces with zero intrinsic dependence.
5. Report the ΔK error simulation (shows coupling is not the problem).
All use data already in `/mnt/project-files/lsp-theory/inputs/` and `/mnt/project-files/lsp-entry/data/`.
To move further (MINOR → ACCEPT) the exempted external-photometry entry test and a metallicity scale independent of the
variables' spectra would be needed.
