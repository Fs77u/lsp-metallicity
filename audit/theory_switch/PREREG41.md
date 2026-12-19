# Pre-registration 41 (cycle 37): is the LSP-amplitude–kinematics relation (cycle 34) caused by blended light?

Written 2026-12-19 06:22 UTC. Cycle 34 (PREREG38): log10 A_LSP rises with V_pec (+10.2σ) in the untouched Gaia-only stars, but
the blending-immune ratio log10(A_LSP/A_puls) gave only +1.6σ, so light from neighbours could matter. **Before any blending
quantity is fetched.** Frozen (`PREREG41_FREEZE.txt`, sha256 included).
## Data and model
gaiadr3.gaia_source ipd_frac_multi_peak and phot_bp_rp_excess_factor by source_id for the cycle-34 stars. Clean = 
ipd_frac_multi_peak == 0 (no second image peak in any transit). Model as cycle 34 Q1 (log10 A_LSP ~ M_Ks bins + V_pec + T_ANN +
log d + |sin b|) plus log10(phot_bp_rp_excess_factor), on clean stars.
- **B41:** V_pec coefficient. "NOT BLENDING" if >= +3.52σ; "BLENDING COULD EXPLAIN IT" if |z| < 1; else "partly".
Cumulative 118 + 1 = 119 → |z| >= 3.52.
