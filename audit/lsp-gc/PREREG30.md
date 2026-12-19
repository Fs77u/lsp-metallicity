# Pre-registration, round 30 (referee items on the within-cluster comparison; written before any round-30 computation)

Context: external referee report on v4.5–4.7 (relayed 2026-12-19 05:55 UTC) asks for robustness of the within-GC
LSP offsets of rounds 18–19 (ANN −0.003 ± 0.043, GALAH +0.006 ± 0.082, APOGEE −0.009 ± 0.054, meta −0.003 ± 0.031).
Estimator unchanged (code/gcfe.py: y ~ cluster FE + M_Ks + (BP−RP)_0 + LSP, cluster bootstrap 1000, clusters ≥2 stars).

## H55 Excluding ω Cen (NGC 5139) and M54 (NGC 6715)
Refit ANN, GALAH, APOGEE, MatisseGauguin and the inverse-variance meta without the two clusters.
Prediction: every offset moves by less than 1σ (of the full-sample SE) and the meta stays within ±2σ of 0.
## H56 v4-like selection (score_lpv ≥ 3 and M_GRP < −2)
Same four systems + meta. Prediction: meta consistent with 0 (|b| < 2σ); MatisseGauguin stays negative.
## H57 flags_gspspec_ann applied (ANN only)
The DR4 ANN flag is a 12-digit string. Two cuts defined from digit values only (the documentation meaning of each digit
is NOT checked before freezing; if checked later it is reported as post hoc):
F1 = no digit equal to 2 or 3 anywhere; F2 = digits 1–7 (positions 0–6) only 0 or 9.
Prediction: offset moves by less than 1σ.
## H58 ANN versus APOGEE, GALAH, DR19 and XP (Andrae+2023 XGBoost) for cool LPVs (descriptive, no verdict)
Field LPV samples of round 14 (APOGEE, DR19, GALAH) and the GC members (vs Harris cluster [Fe/H]); for each pair:
N, Pearson r, median(ANN − other), 1.4826·MAD, slope of (ANN − other) on the other scale, and slope on log A_puls.
Split at teff_gspspec_ann 3500 K.
## H59 Overlap between the three within-GC samples
Count stars shared by ANN/GALAH/APOGEE. Recompute the meta with a JOINT cluster bootstrap (one cluster draw refits all
three systems; meta = inverse-variance mean with weights fixed at the full-sample SEs). Prediction: SE rises by < 20%.
## Discovery rule
Diagnostic round; tests counted: 49 + 4 (H55, H56, H57, H59) = 53; Bonferroni |z| > 3.30.
