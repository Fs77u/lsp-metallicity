# Follow-up 5: quiet-LSP test, cut sensitivity, headline number

Pre-registration: `PREREGISTRATION.md` (commit 7e3200e, pushed before any Q1/Q2 number was computed).
Scripts: `q1_q2.py` (pre-registered Q1, Q2), `q3_matched_amplitude.py` (**exploratory, not pre-registered**).
Results: `results/q1_q2.json`, `results/q3_matched_amplitude.json`.

## Q1 (pre-registered): quiet LSP stars vs all non-LSP stars

| sample | all LSP | quiet third | loud third |
|---|---|---|---|
| APOGEE DR17 (2,724) | −0.359 ± 0.114 | −0.017 ± 0.166 | −0.516 ± 0.173 |
| GALAH DR4 (1,399) | −0.273 ± 0.102 | −0.103 ± 0.147 | −0.378 ± 0.144 |
| SDSS-V DR19 new (2,933) | −0.819 ± 0.126 | +0.548 ± 0.188 | −2.409 ± 0.220 |
| inverse-variance combination | −0.446 ± 0.065 | +0.092 ± 0.095 | −0.832 ± 0.099 |

Tercile edges of the LSP dominant G amplitude are 0.021/0.051 mag for APOGEE, 0.020/0.040 mag for GALAH and 0.018/0.041 mag for DR19.

**Verdict by the pre-registered rule: "supports bias".** The quiet-third β is 4.7σ closer to zero than the all-LSP β and is itself consistent with zero (z = 0.97).

**Why this verdict cannot be read at face value.** I found this confound only after unblinding, so it is a post-hoc caveat. It does not overturn the pre-registered verdict.
- Among the LSP stars themselves, amplitude correlates with metallicity at fixed M_Ks. The slope d[Fe/H]/dlog A is −0.17 for APOGEE, −0.12 for GALAH and −0.31 for DR19.
- The median [Fe/H] of the quiet vs loud LSP terciles is −0.47 vs −0.63 (APOGEE), −0.70 vs −0.73 (GALAH) and −0.44 vs −0.68 (DR19).
- Cutting the LSP class by amplitude while leaving the comparison group untouched therefore removes metal-poor LSP stars, *even if there were no measurement bias at all*. Q1 cannot tell "amplitude-dependent bias" apart from "real metal-poor LSPs are louder". This is the same degeneracy as the paper's Table "zero for the quietest 20 %" row.
- Q1 is therefore a failed discriminating test, not evidence for or against the bias. The pre-registration should have restricted both groups by amplitude.

## Q3 (exploratory): restrict *both* groups to the same small dominant amplitude

| a_dom limit | APOGEE | GALAH | DR19 new | combined |
|---|---|---|---|---|
| < 0.02 mag | −0.38 ± 0.22 | −0.70 ± 0.19 | −0.29 ± 0.20 | −0.46 ± 0.12 |
| < 0.03 mag | −0.60 ± 0.17 | −0.56 ± 0.15 | −0.67 ± 0.16 | −0.61 ± 0.09 |
| < 0.05 mag | −0.73 ± 0.14 | −0.51 ± 0.12 | −0.83 ± 0.14 | −0.67 ± 0.08 |

Among stars that all vary by less than 0.02 mag, LSP stars are still more metal-poor in every survey (combined 4σ).
- A bias proportional to the photometric amplitude cannot produce this, because both groups share the same amplitude range.
- A bias tied to the LSP phenomenon itself, rather than to its amplitude, remains untested.
- This is exploratory and must be labelled as such.

## Q2 (pre-registered, descriptive): sensitivity to sample cuts

- **APOGEE DR17.** Widening Teff to 3000–4700 K and/or requiring S/N ≥ 50 changes n from 2,724 to 2,738 and leaves β at −0.359 to the third decimal.
  - STAR_BAD removes 0 of 3,880 cool LPVs, and FE_H_FLAG ≠ 0 affects 2.
  - The flag-driven selection found in DR19 (follow-up 4) therefore does not operate in DR17.
- **GALAH DR4.** All variants return the identical sample (β = −0.273).
  - *Limitation:* the Gaia DR4 LPV lookup (h02) was only run for stars passing the original cuts. The relaxed variants therefore cannot add stars, so Q2 is **uninformative for GALAH**.

## Headline number (pre-registered rule, Q3 of the pre-registration)

The rule is an inverse-variance mean of DR17 (−0.36 ± 0.11), GALAH (−0.27 ± 0.10) and DR19 new stars without the quality flags (−0.55 ± 0.11).

**β = −0.39 ± 0.06** (χ² = 3.5 for 2 d.o.f.).

With the pre-registered DR19 value (−0.82 ± 0.13) the combination is −0.45 ± 0.07. However, χ² = 12.2 for 2 d.o.f. (p ≈ 0.002), so the surveys disagree, and the conservative value is the one to quote.

## What remains open
- A bias that is specific to LSP stars but independent of amplitude.
- The Teff/[Fe/H] degeneracy. Teff-matched differences are −0.009 ± 0.006 (APOGEE) and −0.028 ± 0.016 (GALAH).
- No spectroscopy-free test in the disk metallicity range. The SkyMapper test (PR #38) is null but underpowered.
