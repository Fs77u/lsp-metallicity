# Pre-registration 45 (cycle 41): blending check in all four samples, for both kinematic relations

Written 2026-12-19 06:27 UTC. Cycle 37 checked blending only in the Gaia-only stars and only for log10 A_LSP. **Before the
blending columns are fetched for the survey stars.** Frozen (`PREREG45_FREEZE.txt`, sha256 included).
## Data and models
gaiadr3.gaia_source ipd_frac_multi_peak and phot_bp_rp_excess_factor by the DR3 ids used for kinematics. Clean =
ipd_frac_multi_peak == 0; log10(phot_bp_rp_excess_factor) added as a control.
- **W45a (LSP amplitude):** cycle-40 model (t44_test.py) on clean stars; V_pec coefficient combined over four samples.
- **W45b (dust):** cycle-35 model (o39_test.py: K−W4 ~ V_pec + controls + log P_puls + log ϖ/σ, ϖ/σ > 10) on clean stars;
  V_pec coefficient combined.
Verdict for each: "NOT BLENDING (ALL SAMPLES)" if combined z >= +3.54 AND >= 2 samples positive at p < 0.05; "BLENDING COULD
EXPLAIN IT" if |z| < 1; else "partly". Cumulative 122 + 2 = 124 → |z| >= 3.54.
