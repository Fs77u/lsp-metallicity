# Pre-registration 37 (cycle 33): main results again with flag-clean ANN (F1)

Written 2026-12-19 06:15 UTC after lsp-gc rounds 30–31: flag-clean ANN (F1 = flags_gspspec_ann contains no digit '2' or '3',
the definition used by lsp-gc) reads LSP stars ~0.09 dex low in clusters; un-flagged ANN mixed in failed fits. **Before any
fit on F1 stars and before flags are fetched for the Gaia-only sample.** Frozen (`PREREG37_FREEZE.txt`).
## Data
F1 from flags_gspspec_ann (survey samples: lsp-gc's ann files already copied; Gaia-only: fetched from gaiadr4.ap_rvs by
source_id). Everything else as the cycle named.
## Tests (cumulative 110 + 3 = 113 → |z| >= 3.52)
- **P1 (cycle 27 H2 on F1):** log A_LSP ~ bins + ANN + T_ANN, high-RVS-S/N half (median within each sample's F1 stars), four
  samples combined. "STILL NEGATIVE ON F1" if z <= −3.52 and >= 3 samples negative at p < 0.05; "GONE ON F1" if |z| < 1; else
  "weaker". Reading stated in advance: F1 ANN is known to read LSP stars low by a roughly constant amount in clusters, so P1
  can show whether the slope among LSP stars survives on clean fits, NOT that it is free of readout bias.
- **P2 (cycle 28 I1 on F1):** K−W4 dust slope, high-S/N half, combined. "DUST TREND ON F1" if z <= −3.52 and >= 2 samples
  negative at p < 0.05; "NOT SEEN" if |z| < 1; else inconclusive.
- **P3 (cycle 31 L1 + F1 metallicity control):** K−W4 ~ V_pec + controls + log P_puls + ANN, on F1 stars; V_pec coefficient
  combined over four samples. "KINEMATIC GRADIENT NOT EXPLAINED BY F1 METALLICITY" if z >= +3.52 and >= 2 samples positive at
  p < 0.05; "EXPLAINED" if |z| < 1; else "partly".
