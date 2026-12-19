# PREREG11 — round 10 (written for the next session; nothing computed): slow variability of faint giants

Written 2026-12-19 after PREREG9 (1,500 faint single GALAH giants: fast variability +0.13 ± 0.07, exploratory slow part −0.115 ± 0.049)
and the X results. Frozen by sha256 + time in PREREG11_FREEZE.txt. K becomes 26 (adds S1, S2); discovery level |z| > 3.12.

## Hypothesis
Giants fainter than the usual LSP luminosities (−3.5 <= M_Ks < −2.5) show slow (months–years) variability that is larger in metal-poor
stars, while their fast (hours) variability follows the Kepler granulation trend (larger in metal-rich stars). If true, the long-period
phenomenon behind LSPs reaches far down the red giant branch.

## Data
Gaia DR4 epoch G for (a) 3,000 more random faint single GALAH giants (discovery, together with the 1,500 already in data/epoch_faint)
and (b) 3,000 random faint single giants of sample X (RUWE < 1.2, not RV-variable; replication). Same cleaning as PREREG9.
slow = sqrt(max(total² − fast², 0.01 noise²)), total = 1.4826 MAD of the cleaned epoch magnitudes, fast as PREREG9.
## S1 (MAIN): PREREG8 R14 model with log10 slow as outcome. Prediction: slope < 0. Rule: discovery z < −3.12 and X z < −1.645.
## S2: the same with log10 fast. Prediction: slope > 0 (Kepler). Rule: z > 3.12 in discovery and z > 1.645 in X → "fast variability
follows Kepler".
Also report: Lomb–Scargle periods of the slow part for the 10% most variable metal-poor and metal-rich faint giants (descriptive).
