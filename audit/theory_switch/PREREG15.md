# Pre-registration 15 (cycle 11): what is the dust made of — less silicate at low metallicity?

Written 2026-12-19 ~05:00 UTC, after cycle 10, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG15_FREEZE.txt`).

## Why
O-rich dust is mostly silicate, which needs Si and Mg; theory expects it to fade at low metallicity. Metal-poor globular-
cluster giants show a featureless mid-IR excess attributed to metallic iron grains (McDonald et al. 2010, "Rusty old stars").
If metal-poor field LPVs make more dust but of a featureless kind, the 10-µm silicate emission (inside W3) should be WEAKER
relative to the total excess at low [M/H].
Already seen (cycle 9, descriptive): W3−W4 is redder at low [M/H] (−0.24 mag/dex), which points the same way; the test
below is therefore partly anticipated, and is stated with that caveat.

## Variables
O-rich stars with good W3 and W4 (PREREG12/13 cuts; DR19 sentinel-K star removed). Continuum at 12 µm interpolated in
log(wavelength) between K_s (2.2 µm) and W4 (22 µm): W3_cont = K + 0.737 (W4 − K). Silicate index
Si = W3_cont − W3 = (K − W3) − 0.737 (K − W4) (positive = W3 brighter than the continuum = silicate emission).
Model: Si ~ M_Ks bins + XP [M/H] + T_eff + extinction + (K − W4) (total excess held fixed). OLS HC1; three-survey combination.
**Multiple testing: cumulative 58 + 2 = 60 → |z| >= 3.35.** Discovery: also p < 0.05, same sign, in >= 2 surveys.

## Tests and rules
- **S1 all O-rich stars with W3 and W4:** [M/H] coefficient. "LESS SILICATE AT LOW [M/H]" if >= +3.35 sigma; "MORE SILICATE
  AT LOW [M/H]" if <= −3.35 sigma; else "not detected".
- **S2 dusty half:** the same model in stars with K − W4 above the pooled median of the three surveys (dust dominates the
  colour there). Same rule.

## Not done
No other continuum definitions, bands or splits; anything else exploratory.
