# Pre-registration, round 19 (written after round 18, before any round-19 computation)

Known (round 18): GSP-Spec ANN (second pipeline on the same RVS spectra) shows NO within-GC LSP offset (−0.003 ± 0.043,
539 stars, 78 clusters), unlike MatisseGauguin (−0.11 ± 0.06); difference +0.11 ± 0.07. On ANN the field LSP–non-LSP
difference at fixed M_Ks is −0.078 ± 0.010 (DR19 −0.067 ± 0.011, GALAH −0.119 ± 0.022; APOGEE only 21 stars).
Coverage (counts only, round 5): GALAH DR4 flag_fe_h = 0 for 104 rows among GC/OC LPV member ids; earlier within-GC GALAH
sample (A_puls > 0) was 19 stars in 5 clusters.

## H41 Non-RVS spectroscopy also shows no within-cluster LSP offset (expanded GALAH and APOGEE samples)
Within-GC estimator as rounds 15–18 (code/gcfe.py), LSP indicator, sample: GC members, not ellipsoidal, score_lpv ≥ 1,
any M_RP, DR4 Fourier model present (LSP status defined), finite M_Ks and colour.
- V41a GALAH DR4 fe_h (flag_fe_h = 0). V41b APOGEE DR17 FE_H (FE_H_FLAG = 0). Low power declared.
- V41c meta of within-GC LSP offsets over systems not trained on each other and not RVS: GALAH, APOGEE (this round),
  plus GSP-Spec ANN (round 18). XP is excluded (trained on APOGEE).
Verdict: "NO OFFSET" if V41c within 2σ of 0 AND its 95% interval excludes −0.078 (the field ANN difference);
"OFFSET" if V41c ≤ −0.04 at ≥ 2σ; otherwise "not excluded".
## H42 (field, the paper's signal on bias-checked scales) — discovery test declared here
The field LSP–non-LSP metallicity difference ΔZ on GSP-Spec ANN, recomputed with metallicity as y and fixed-M_Ks bins,
separately for DR19 and GALAH (independent star sets). ALREADY COMPUTED in round 18 (descriptive), so this is NOT blind; it is
registered here only so the discovery rule is explicit. DISCOVERY of "LSP stars are more metal-poor on a scale with no
within-cluster LSP offset" requires: H41 verdict "NO OFFSET", DR19 ΔZ < 0 at |z| > 3.22 (37 tests), and GALAH ΔZ < 0 at ≥ 2σ.
Because the field numbers were seen before writing, any positive verdict is labelled "post hoc for the field part".
