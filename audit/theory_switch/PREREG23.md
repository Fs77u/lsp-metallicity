# Pre-registration 23 (cycle 19): dust / LSP amplitude / pulsation amplitude on Gaia DR4 GSP-Spec ANN [M/H], no correction

Written 2026-12-19 ~05:55 UTC. Reason: the globular-cluster thread (lsp-gc/, round 18-19, via the coordinator) found that the
ANN analysis of the Gaia RVS spectra (gaiadr4.ap_rvs.mh_gspspec_ann) does NOT read LSP stars low inside globular clusters
(-0.003 +/- 0.043, 78 clusters), unlike the MatisseGauguin values used in cycle 15 (-0.11 +/- 0.06). ANN is not trained on
APOGEE labels. So ANN gives a check of the cycle 1-17 trends that is independent of the APOGEE system AND has no known
LSP-dependent reading bias, without the cycle-16 instrumental-variable correction.
**Written before any slope with ANN [M/H] was computed.** Only coverage counts were looked at: ANN values (copied read-only
from lsp-gc/data/dr4_rvs_ann*.parquet, fetched there from gaiadr4.ap_rvs) exist for GALAH 1,303/1,304, DR19 2,943/2,947,
APOGEE 2,555/2,557 of the stars that pass the usual K-band sentinel cut. The strict flag rule (first 13 flag characters '0')
leaves 0 stars for ANN, so no flag cut is used (as in lsp-gc round 18). Frozen by commit on `claude/lsp-theory-prereg`
(hash/time in `PREREG23_FREEZE.txt`).

## Model (fixed, identical to cycle 15 U1/U3/U4 in u19_test.py, only the metallicity column changes)
Samples, O-rich cut (GALAH flags/C-O, DR19 C-O, APOGEE all), K-W4 (AllWISE quality as before), M_Ks 0.25-mag bins, T_eff and
extinction controls for K-W4, OLS with HC1 errors, inverse-variance combination over the three surveys.
Metallicity: mh_gspspec_ann, all finite values, by DR4 source_id (GALAH source_id, DR19 sid, APOGEE source_id).
- **Y1 dust:** K-W4 (O-rich) on ANN [M/H] + T_eff + extinction.
- **Y2 LSP amplitude:** log10 A_LSP (stars with an LSP) on ANN [M/H].
- **Y3 pulsation amplitude:** log10 A_puls (A_puls > 0) on ANN [M/H].

## Rules
Cumulative tests 81 + 3 = 84 -> |z| >= 3.43 (two-sided Bonferroni 0.05).
- "SURVIVES" if combined z <= -3.43 AND at least 2 of the 3 surveys have p < 0.05 with negative sign.
- "NOT SEEN" if |combined z| < 1 and the XP slope on the same stars would be >= 3 se in size.
- otherwise "inconclusive".
A "discovery" label for the dust trend additionally needs Y1 SURVIVES; Y2/Y3 alone are about amplitudes, which the earlier
cycles already established on RVS.
Descriptive (not tests): XP slope on the same stars and the ratio ANN/XP; per-survey slopes; the same three fits restricted
to stars with ANN upper-lower < 0.2 dex.

## Caveats stated in advance
- ANN vs MatisseGauguin is one pipeline comparison; a shared spectral effect that both pipelines miss cannot be excluded.
- The field LSP-vs-non-LSP ANN offset reported by lsp-gc (DR19 -0.07, GALAH -0.12) is not a bias inside clusters; it does not
  enter these regressions except through the samples themselves.

## Not done
No other flag rules, no calibration, no other samples; anything else is exploratory and labelled as such.
