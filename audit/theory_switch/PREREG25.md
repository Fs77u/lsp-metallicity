# Pre-registration 25 (cycle 21): the untouched Gaia-only sample of cycle 18, with ANN [M/H] instead of MatisseGauguin

Written 2026-12-19 after cycle 18 (MG RVS: dust −4.0σ, LSP amplitude −10.7σ, pulsation amplitude −9.5σ) and cycle 19 (ANN in
the survey samples: dust −3.43σ, pulsation amplitude trend gone). **Before ANN values for these stars are fetched.** Frozen by
commit on `claude/lsp-theory-prereg` (hash/time in `PREREG25_FREEZE.txt`; commit time binding).

## Sample and model (fixed)
Exactly the cycle-18 sample (x22_test.py: 5,179 stars after excluding used stars and M_Ks < −4.5), restricted to stars with a
finite gaiadr4.ap_rvs.mh_gspspec_ann (fetched by source_id, no flag cut, as in cycle 19). Same model as cycle 18 with
[M/H] = mh_gspspec_ann and T_eff = teff_gspspec_ann for X1 (if missing, teff_gspspec_calib).
- **A1 dust:** K−W4 ~ bins + ANN [M/H] + T_eff.
- **A2 LSP amplitude:** log10 A_LSP ~ bins + ANN [M/H].
- **A3 pulsation amplitude:** log10 A_puls ~ bins + ANN [M/H].
- **A4 pipeline difference (pre-stated, two-sided):** (MG strict [M/H] − ANN [M/H]) ~ bins + log10 A_tot, on stars with both.
  A negative coefficient means MG reads larger-amplitude stars lower than ANN does.
Cumulative tests 86 + 4 = 89 → |z| >= 3.45. Single survey: can replicate or not, not establish a discovery.
Verdicts A1–A3: "REPLICATED ON ANN" if z <= −3.45; "NOT SEEN ON ANN" if |z| < 1; else inconclusive.
A4: "MG READS LARGE-AMPLITUDE STARS LOW" if z <= −3.45; "NO PIPELINE DIFFERENCE" if |z| < 1; else inconclusive.
Caveat stated in advance for A4: as in cycle 17 W3, if true metallicity relates to amplitude, noise differences between the
two pipelines can produce a coefficient without a bias; A4 is read as evidence, not proof.
Descriptive: longitude halves; MG slopes on the same stars.
