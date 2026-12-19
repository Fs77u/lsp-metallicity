# Pre-registration 2: is the field-star LSP–metallicity relation partly an age/mass relation?

Written 2026-12-19 ~04:20 UTC, after the results of PREREG.md were seen and **before any quantity below was computed**.
Frozen by commit on branch `claude/lsp-theory-prereg` (hash and time in `PREREG2_FREEZE.txt`). Only data availability counts
were looked at beforehand (GALAH: 1,357 stars with flag_o_fe = 0; DR19: 2,493 with o_h).

## Why this question (from what was already seen)
- PREREG.md: the LSP amplitude falls with [Fe/H] in weak AND strong pulsators; the weaker slope in strong pulsators is what
  detection masking predicts. The pulsation amplitude itself also falls with [Fe/H] in the field (metal-poor field giants
  pulsate more strongly at fixed M_Ks).
- v4 thread (relayed 04:02 UTC): in globular clusters, where all giants have about the same mass, metal-RICH stars pulsate more
  strongly. Field and clusters go opposite ways.
- A possible common explanation: in the field, low [Fe/H] also means old and low-mass. At fixed luminosity a lower-mass giant has
  a less massive envelope, larger amplitudes and possibly more LSP activity. Then part of the field "metallicity" effect would
  be an age/mass effect, which clusters (single age, single mass per cluster) would not show.

## Hypothesis H-age
At fixed [Fe/H] and M_Ks, alpha-enhanced (older, lower-mass) field giants are more often LSP-dominant and have larger LSP and
pulsation amplitudes; adding [O/Fe] as an age proxy weakens the [Fe/H] coefficient.

## Data and variables (fixed)
Same samples and code paths as PREREG.md (`switch_test.py` loaders; GALAH DR4 and DR19 new stars without flags, 15 duplicates
removed from DR19). Age proxy OFE: GALAH `o_fe` with `flag_o_fe == 0`; DR19 `o_h - fe_h` (same ASPCAP row), finite values.
Stars without OFE are dropped from ALL fits below so that "with" and "without OFE" fits use identical stars.
Combination: inverse-variance mean over GALAH and DR19.

## Tests
- Q1 (dominance): logit y ~ M_Ks bins + FE + OFE. theta = OFE coefficient; beta_FE with OFE vs beta_FE without OFE (same stars).
- Q2 (LSP amplitude, has_LSP stars): log10 A_LSP ~ bins + FE + OFE (OLS, HC1).
- Q3 (pulsation amplitude, A_puls > 0): log10 A_puls ~ bins + FE + OFE (OLS, HC1).

## Decision rules (fixed)
- **AGE/MASS CONTRIBUTES** if theta > 0 at >= 3 sigma (combined) AND |beta_FE| (combined) drops by >= 30% when OFE is added.
- **METALLICITY ITSELF** if theta < 1 sigma (or negative) AND |beta_FE| changes by < 15%.
- Otherwise **INCONCLUSIVE**.
Q2 and Q3 are reported with their OFE coefficients and significances; "supportive of H-age" if both OFE coefficients are > 0 at
>= 2 sigma combined. Known caveat stated in advance: [O/Fe] of cool giants is noisy (molecular lines), which biases theta toward
zero (a null result is weaker evidence than a positive one); [O/Fe] and [Fe/H] are correlated in the disc, which inflates errors.
