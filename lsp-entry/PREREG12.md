# PREREG12 — round 11: how much does ASAS-SN misclassification dilute the C1 slope?

Written 2026-12-19 ~07:05 UTC after PREREG2 (ASAS-SN C1 −0.11 ± 0.07; catalogue-based in the same stars −0.65 ± 0.10; agreement in
catalogued stars: 188/275 DR4 LSP-dominant recovered, 187/481 DR4 non-LSP called LSP) and before any number below was computed.
Frozen by sha256 + time in PREREG12_FREEZE.txt. K becomes 28 (adds M2, M3); discovery level |z| > 3.13.
Data: results/lc_asassn.parquet (the 06:15 snapshot, 4,877 usable) and results/prereg1_stars.parquet. No new download.

## M1 (calibration, descriptive): catalogued stars (score>=3) with usable ASAS-SN light curves, DR4 label = reference truth.
Se = P(ASAS-SN LSP-dom | DR4 LSP-dom), Fp = P(ASAS-SN LSP-dom | DR4 non-LSP), with 2000-sample bootstrap. Also logit of
"ASAS-SN label correct" on [Fe/H] + M_Ks bins, separately in DR4 LSP and non-LSP stars (differential misclassification check).
Fp for giants NOT in the catalogue cannot be calibrated (no reference truth). Main assumption: Se and Fp as in catalogued stars.
Variant: Se, Fp from the least variable third of catalogued stars (sigma_G tercile, closest to non-catalogued giants).

## M2 (MAIN): forward model
For every one of the 4,877 usable giants: true LSP-dominant ~ Bernoulli(expit(a_bin + beta_true [Fe/H])), with a_bin set so that the
true LSP fraction in each M_Ks bin equals (observed fraction − Fp)/(Se − Fp) (clipped to [0.01, 0.99]); observed label ~ Bernoulli(Se) if
true LSP else Bernoulli(Fp); Se, Fp drawn from their bootstrap distribution in each of 1000 simulations; fit the C1 logit.
beta_true in {0, −0.2, −0.4, −0.6}. Report the median and central 95% of simulated observed slopes for each.
Rule (for beta_true = −0.4, the X entry-corrected value): observed −0.106 inside the central 95% → "ASAS-SN C1 is consistent with a
true slope of −0.4 diluted by misclassification"; above the 97.5% point → "misclassification alone cannot explain the weak ASAS-SN
slope". Same statement reported for −0.6 and 0.
## M3: misclassification-corrected maximum-likelihood slope
P(observed LSP) = Fp + (Se − Fp) expit(a_bin + beta [Fe/H]) with Se, Fp fixed; uncertainty by 500 bootstrap resamples of the stars
with Se, Fp redrawn each time. Rules: beta < 0 with z < −3.13 → "association seen in external photometry after correcting for
misclassification"; |z| < 1 → "not seen"; else gray. Variant (reported, no verdict): the least-variable-tercile Se, Fp.
