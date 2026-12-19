# SELECTION BIAS ANALYSIS — catalogue entry, classification and the estimand

Independent final referee, lsp-metallicity Version 4, 19 December 2026.
Computed results are from scripts in `analysis/code/` run by this referee on the shared input tables
(`/mnt/project-files/lsp-theory/inputs/`, `/mnt/project-files/lsp-entry/data/universe.parquet`,
`galah_lpv_all.parquet`), using the repository's own fitting library (`audit/auditlib`, branch
`claude/lsp-v4-referee5`, commit 87acdb8). Outputs: `analysis/selection_analysis.json`, `analysis/survey_reanalysis.json`.

## 1. Two different estimands

- θ_cat = d logit P(dominant period is an Eq. 10 LSP | star in DR4 LPV catalogue, score_lpv ≥ 3, M_Ks) / d[Fe/H].
  This is what every number in the paper estimates (Sect. 3.1, Eq. 1; `audit/referee5/t_common.py::beta`).
- θ_pop = d logit P(star has an LSP | red giant, M_Ks) / d[Fe/H]. This is what the Aims ("whether the occurrence of LSPs
  depends on the chemical composition of the star at fixed luminosity") and Conclusions ("LSP incidence at fixed
  luminosity is associated with measured metallicity") talk about.

θ_cat = θ_pop requires (i) entry independent of LSP status given [Fe/H] and M_Ks, or entry independent of [Fe/H];
and (ii) P(LSP dominant | LSP present) independent of [Fe/H]. Version 4 itself shows that neither holds:
entry depends on [Fe/H] (−0.94 ± 0.08 APOGEE, −0.69 ± 0.06 GALAH, Sect. 4.3) and dominance depends on pulsation amplitude,
which depends on [Fe/H] (Sects. 4.3, 4.5, 4.7).

## 2. Causal structure

```
[Fe/H] ──► A_puls ──┐
   │                ├──► total variability σ_G ──► catalogue entry (S)
   ├──► A_LSP ──────┘                │
   │      ▲                          │
   │   LSP present (L) ──────────────┘ (through A_LSP)
   │      │
   └──► (?) L                  outcome Y = 1[L and A_LSP > A_puls and A_LSP below Eq.10 boundary]
```

- S is a descendant of L (an LSP adds variability) and of [Fe/H] (through A_puls and A_LSP). S is therefore a
  collider on the path [Fe/H] → S ← L. Conditioning on S (using only catalogue members) opens that path.
- Y is not L. Y is a deterministic function of L, A_LSP and A_puls. Even with no arrow [Fe/H] → L, Y depends on [Fe/H]
  through A_LSP and A_puls. **Computed:** adding log A_LSP and log A_puls as covariates gives complete separation in all
  surveys (β → ±10², SE → 10⁵; `survey_reanalysis.json`, hurdle rows "+logA_puls+logA_LSP"), which confirms that the
  outcome is fixed by the two amplitudes once an LSP is present.

## 3. Results computed by this referee

### 3.1 The GALAH parent sample (catalogue-free denominator)
`universe.parquet` (10,487 bright cool GALAH giants, the parent sample of `x_galah_entry.py`):
entry fraction (score_lpv ≥ 3) 15.0%; β_entry = −0.69 ± 0.06 (reproduces the paper; the fit reports
`converged = False`, probably a degenerate luminosity bin, value unchanged); among the 1,577 entrants β = −0.28 ± 0.10.

**Worst-case bounds on θ_pop (Manski type).** Only 15% of the parent giants have a classification. Filling the 85%
non-entrants with "no LSP" gives β = −0.72 ± 0.07; with "LSP" gives +0.37 ± 0.07 (non-converged). The identified
set for θ_pop therefore contains zero by a wide margin. This is not a criticism that can be removed by better
statistics; it means θ_pop is not identified without a model of the LSP rate among non-entrants. (Attempts to
compute intermediate cases with a constant non-entrant rate produced non-converged fits and are not reported.)

### 3.2 Toy forward model of catalogue entry
`selection.py::toy`. 200,000 synthetic giants, LSP occurrence fixed at 45% and **independent of [Fe/H]**;
log A_puls and log A_LSP linear in [Fe/H] with scatter; entry probability a logistic function of log σ_G (total
variability) with noise; Y = LSP present and A_LSP > A_puls. Parameters are illustrative (entry fraction 38–52%, not 15%),
not fitted.

| case | β_entry | β_dom, no selection | β_occ, entrants | β_dom, entrants (paper estimand) |
|---|---|---|---|---|
| A: d log A_puls/d[Fe/H] = −0.18, d log A_LSP/d[Fe/H] = −0.20 | −0.62 | −0.09 | +0.14 | +0.05 |
| B: A_LSP independent of [Fe/H] | −0.41 | +0.24 | +0.25 | +0.57 |
| C: no amplitude–metallicity relation (pure collider) | −0.02 | −0.05 | −0.02 | −0.00 |
| D: −0.18 / −0.30, stricter entry | −0.77 | −0.25 | +0.02 | −0.26 |
| E: entry on A_puls only (no collider path) | −0.61 | −0.09 | −0.03 | −0.29 |
| F: −0.36 / −0.20 (DR19-like) | −1.04 | +0.21 | +0.39 | +0.60 |

What this shows (and does not show):
1. With **zero** intrinsic metallicity dependence of occurrence, the paper's estimand ranges from −0.29 to +0.60 for
   plausible amplitude relations and entry functions. The observed survey slopes (−0.27 to −0.82) are of the same order.
2. The pure collider (case C) induces almost nothing, and cannot reproduce β_entry ≈ −0.7. The observed entry slope
   therefore requires an amplitude–metallicity relation, and it is that relation, together with the dominance
   definition, that can create the slope (cases D, E).
3. Selection can change the sign (A: −0.09 → +0.05; E: −0.09 → −0.29). "Conditioning on entry can create or modify the
   slope" (abstract) is therefore correct, and the direction is not known a priori.
4. A toy model cannot decide what happens in the real catalogue. It only shows that the observed slope is within the
   range that selection plus dominance classification produce with no physical dependence. The burden is on the paper
   to fit such a model to the real entry rates (Sect. 3.1 data exist) and the real amplitude distributions.

### 3.3 Dominance versus occurrence in the three surveys (hurdle decomposition)
`surveys.py`, same samples as Table 1 (reproduced: APOGEE −0.359 ± 0.115, GALAH −0.273 ± 0.102, DR19 flag-free
−0.548 ± 0.105; DR19 flag-passing rebuilt from the flag-free table −0.798 ± 0.127, 2,927 stars).

| survey | dominant (paper) | occurrence: any LSP-region period | occurrence with A_LSP ≥ 0.01 mag | d log A_LSP/d[Fe/H] (LSP present) | dominance given LSP present, A_puls>0 |
|---|---|---|---|---|---|
| APOGEE | −0.36 ± 0.11 | −0.31 ± 0.12 | −0.50 ± 0.12 | −0.157 ± 0.023 | −0.33 ± 0.19 |
| GALAH | −0.27 ± 0.10 | −0.15 ± 0.11 | −0.24 ± 0.11 | −0.050 ± 0.018 | −0.35 ± 0.17 |
| DR19 flag-free | −0.55 ± 0.11 | −0.37 ± 0.11 | −0.84 ± 0.11 | −0.293 ± 0.022 | −0.80 ± 0.18 |
| DR19 flag-passing | −0.80 ± 0.13 | −0.64 ± 0.13 | −1.18 ± 0.14 | −0.338 ± 0.025 | −0.95 ± 0.21 |

Readings:
- Occurrence (any published period in the LSP region) is weaker than dominance in every survey; in GALAH it is 1.4σ.
- Occurrence above a fixed amplitude floor is *stronger* than plain occurrence. Large LSPs are more common at low
  metallicity; small ones less so. The signal is an amplitude-distribution signal at least as much as an occurrence signal.
- **The survey-to-survey ordering of β follows the ordering of the LSP-amplitude–metallicity slope**
  (GALAH −0.05 → APOGEE −0.16 → DR19 −0.29/−0.34; β −0.27 → −0.36 → −0.55/−0.80). This is what one expects if the
  slope is driven by the amplitude–metallicity relation, which the paper itself suspects is at least partly a measurement
  effect for XP (Sect. 5, within-GC amplitude slopes). It also offers a candidate explanation for the between-survey
  heterogeneity that the paper calls unexplained. (Four points; suggestive, not a test.)
- About 33% of stars with an LSP have no other published period (A_puls = 0); they are "dominant" by construction.

### 3.4 Boundary dependence
β as a function of the Eq. 10 amplitude-limit factor f (computed; reclassification reproduces the published labels for
100% of stars at f = 1):

| f | 0.3 | 0.5 | 0.7 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|
| APOGEE | +0.05 | −0.09 | −0.20 | −0.36 | −0.40 | −0.45 |
| GALAH | −0.17 | −0.22 | −0.27 | −0.27 | −0.25 | −0.23 |
| DR19 flag-free | −0.32 | −0.48 | −0.53 | −0.55 | −0.50 | −0.42 |

(SE ≈ 0.10–0.13 throughout.) The APOGEE dependence on f is monotonic and strong; GALAH and DR19 keep 80–90% of their
slope at f = 0.5. Eq. 10 is an amplitude *upper* limit (A < 1e-7 P^2.5), so lowering f removes the largest-amplitude
long-period signals. In APOGEE, 166 LSP-dominant stars with A between 0.5 and 1 times the boundary (6% of the sample,
median [Fe/H] −0.64 against −0.56 for the others) carry about a third of the slope (excluding them: −0.24 ± 0.12).

### 3.5 Cluster-robust uncertainties
Sandwich SEs clustered on 10°×10° RA/Dec cells (206–281 cells): ratio to inverse-Hessian SE 0.96 (GALAH), 1.04 (APOGEE),
1.09 (DR19 flag-free), 0.97 (DR19 flag-passing). Spatial correlation at this scale does not inflate the errors.

## 4. Assessment
- The paper's statement that it "has not modelled" entry is accurate, and the abstract now names it. But the abstract and
  Conclusions still describe the quantity as LSP *incidence* / *occurrence*. Given §3.1 (θ_pop not identified) and §3.3
  (dominance ≠ occurrence), that wording is not supported. Required wording is in REQUIRED_MANUSCRIPT_CHANGES.md A1–A3.
- Catalogue-entry selection is not, by itself, a proof that the association is spurious: the toy model shows that the
  pure collider path is weak, and that selection can push in either direction. What it does show is that the observed
  slope lies inside the range produced without any intrinsic dependence, so no intrinsic dependence can be claimed.
- Exploratory work outside version 4 (`lsp-entry/RESULTS.md`, PREREG1: IPW-corrected −0.64 ± 0.14) weights entrants by
  1/P(entry | σ_G, G, n_obs, M_Ks). Because σ_G contains the LSP signal, this conditions on a descendant of L and does not
  close the collider path; it also cannot recover θ_pop outside the support of entrants. It was not used in this
  evaluation of version 4.
