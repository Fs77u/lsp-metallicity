# Pre-registration 7 (cycle 4): is the metallicity real, or is the metallicity READOUT lowered in variable stars?

Written 2026-12-19 ~04:50 UTC, after PREREG6 results were seen, **before any quantity below was computed**. Frozen by commit
on `claude/lsp-theory-prereg` (hash/time in `PREREG7_FREEZE.txt`).

## Why
Every metallicity result so far (LSP amplitude, LSP dominance, pulsation amplitude, dust) has the form "stars measured as
metal-poor are more variable / dustier". A measurement artefact would make the same pattern: in strongly variable, dusty
stars with extended atmospheres, spectral lines can look weaker, so both spectroscopic and XP pipelines may read them as
metal-poor. A test that does not use the star's own spectrum is needed. Height above the Galactic plane |Z| is such a
variable: metal-poor (thick-disc/halo) stars sit farther from the plane, but |Z| is computed from position and parallax only.
If the metallicity effect is real, the outcomes must rise with |Z| by about (outcome slope on [M/H]) × (slope of [M/H] on
|Z|). If it is an artefact of the readout, the outcomes need not change with |Z| at all.
Caveat stated in advance: |Z| also tracks age and mass (thick disc is old), so a positive result means "real population
effect (metallicity and/or age)", not "metallicity alone". Interstellar extinction is larger near the plane, which would bias
the K−W3 test AGAINST the predicted sign (conservative).

## Set-up
Samples GALAH, DR19 (no flags, 15 duplicates removed), APOGEE as before; stars with XP [M/H].
|Z| (kpc) = |sin b| / parallax[mas] (b from ra/dec via astropy for GALAH and DR19; APOGEE's l, b columns). Parallaxes are
those already used for M_Ks. Stars with |Z| > 3 kpc dropped (none expected).
Outcomes: Y1 = K−W3 (WISE subset, controls T_eff), Y2 = log10 A_puls (A_puls > 0), Y3 = log10 A_LSP (has_LSP),
Y4 = LSP dominance y (logit). All with M_Ks bins. OLS HC1 / logit as before. Combination over three surveys.
For each outcome: reduced form R = slope of Y on |Z|; first stage F = slope of XP [M/H] on |Z| (same stars, same controls);
OLS slope O = slope of Y on [M/H]; predicted R_pred = O × F; Wald ratio IV = R / F (delta-method error).
**Multiple testing: cumulative 20 + 4 = 24 → each outcome test at alpha = 0.05/24, |z| >= 3.08.**

## Decision rule (per outcome Y1–Y4)
Require first the first stage: F <= −3.08 sigma combined (metallicity falls with |Z|); otherwise "test not possible".
- **REAL POPULATION EFFECT** if R has the sign of R_pred at >= 3.08 sigma.
- **READOUT ARTEFACT FAVOURED** if |R| < 1 sigma while |R_pred| / se(R) >= 3 (the effect should have been seen).
- Otherwise **INCONCLUSIVE**.
The IV estimate versus O (difference in sigma) is reported descriptively; IV much larger than O would point to age/mass
adding to metallicity, IV ≈ O to metallicity alone (not decisive, see caveat).

## Not done
No other height cuts, kinematic variables or outcomes; anything else exploratory.
