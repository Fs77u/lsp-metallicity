# Pre-registration, round 6 (written after round 5, before any round-6 computation)

Known: within-GC amplitude-dependent bias, meta-analysis over XP/APOGEE/GALAH: b_GC = −0.21 ± 0.07 (z = −3.0); open
clusters −0.26 ± 0.20. GC slope at fixed M_Ks and colour: +0.06 ± 0.08. Field slopes at fixed M_Ks and colour (residual
cov/var): GALAH −0.07, DR19 −0.37, APOGEE −0.49 (round 4, V18d). The three surveys disagree strongly with each other.

## H18 (round 6): a single bias b plus a single true slope δ explains all three field surveys
Idea: if the field trend were a real effect, the slope would be similar in every survey. If it is a bias proportional to
log A, the apparent slope is ≈ b·var(log A)/var([Fe/H]) and is large where the survey's metallicity spread is small.
Model per survey s (residuals after M_Ks bins and (BP−RP)_0, A_puls > 0; GALAH, DR19 no-flag, APOGEE with GALAH
duplicates removed):  C_s = δ·Vt_s + b·VA_s,  Vm_s = Vt_s·(1 + 2bδ) + b²·VA_s,
with C_s = cov(FE, log A), Vm_s = var(FE), VA_s = var(log A) measured; unknowns δ, b and Vt_s. Fitted by weighted least
squares on C_s (weights from 1,000 bootstrap replicates per survey, Vm and VA re-drawn with them); uncertainties of δ and b
from refitting each bootstrap replicate. 3 data points, 2 shared parameters → 1 degree of freedom.
Predictions if H18 holds:
 (i) b_field < 0 at ≥ 2σ, and |b_field − b_GC| < 2σ (b_GC = −0.21 ± 0.07, from different stars: GC members);
 (ii) δ_field within 2σ of δ_GC = +0.06 ± 0.08;
 (iii) goodness of fit p > 0.05 (1 dof).
Refuted if b_field ≥ 0, or b_field differs from b_GC at ≥ 3σ, or p < 0.01.
Reference model "real effect, no bias" (b = 0): goodness of fit reported (2 dof).
## Discovery rule
Hypothesis-level tests: 18 + 1 = 19 → Bonferroni |z| > 3.28. H18 becomes a discovery if b_field < 0 at ≥ 3.28σ and
(i)–(iii) hold: the bias is then measured independently in field stars and in cluster stars with consistent values.
Caveat stated in advance: survey-to-survey differences can also come from different target selection, populations or
metallicity scales; this test cannot exclude those.
