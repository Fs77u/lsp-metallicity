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

---
## Q4 (pre-registered addendum, commit 4de67f0): LSP boundary scaled by f in three surveys

| f | APOGEE | GALAH | DR19 new (no flags) | combined |
|---|---|---|---|---|
| 0.3 | +0.05 ± 0.12 | −0.17 ± 0.11 | −0.32 ± 0.11 | −0.16 ± 0.06 |
| 0.5 | −0.09 ± 0.11 | −0.22 ± 0.10 | −0.48 ± 0.10 | −0.27 ± 0.06 |
| 0.7 | −0.21 ± 0.11 | −0.27 ± 0.10 | −0.53 ± 0.10 | −0.35 ± 0.06 |
| 1.0 | −0.36 ± 0.11 | −0.27 ± 0.10 | −0.55 ± 0.11 | −0.39 ± 0.06 |
| 1.5 | −0.42 ± 0.11 | −0.25 ± 0.10 | −0.50 ± 0.11 | −0.39 ± 0.06 |
| 2.0 | −0.47 ± 0.12 | −0.23 ± 0.10 | −0.42 ± 0.10 | −0.37 ± 0.06 |

**Verdict (rule): "small-sample fragility".** At f = 0.5 the combination is still −0.27 ± 0.06 (4.5σ).
- The size of β does depend on where the boundary is drawn: it shrinks by about 30 % at f = 0.5 and 60 % at f = 0.3.
- Wider boundaries leave it stable.
- Our f = 1 classifications reproduce the stored ones in 100 % of stars.

## Q5 (pre-registered addendum): stars that would be in the catalogue without their LSP

Q5 keeps only stars whose largest non-LSP (pulsation) period has a G semi-amplitude of at least A_min. In those stars, "LSP present" means another published period sits at 4–15 times the pulsation period.

| A_min | APOGEE | GALAH | DR19 new | combined | + log A_puls covariate |
|---|---|---|---|---|---|
| **0.03 (main)** | +0.44 ± 0.20 (955) | +0.24 ± 0.18 (409) | +0.32 ± 0.21 (861) | **+0.33 ± 0.11** | +0.02 ± 0.12 |
| 0.02 | −0.12 ± 0.16 | +0.07 ± 0.15 | −0.04 ± 0.17 | −0.03 ± 0.09 | −0.21 ± 0.10 |
| 0.05 | +1.05 ± 0.29 | +0.53 ± 0.27 | +0.93 ± 0.36 | +0.81 ± 0.17 | +0.44 ± 0.18 |

**Verdict by rule: "gray".** The combined β is neither ≤ −2σ nor within 1σ of zero.
- In substance, the result is stronger than gray, and it goes the *other way*: among clearly pulsating giants, a secondary LSP is *less* common in metal-poor stars (3σ).
- With the pulsation amplitude as a covariate, it is consistent with zero.
- The limitation stated in advance applies here. Metal-poor field giants pulsate more strongly (the median [Fe/H] rises from −0.62 to −0.50 as A_puls falls from ≥0.03 to 0.01–0.02 mag in APOGEE). A large pulsation makes a secondary LSP harder to detect, and the injection tests of the paper predict a positive detection bias of +0.2 to +0.6.
- So the Q5 sign is what detection bias alone would produce. The test therefore cannot tell "no metallicity effect in strongly pulsating giants" from "effect hidden by detection".

## Q6 (EXPLORATORY, after Q5): where the signal lives

| | APOGEE | GALAH | DR19 new | combined |
|---|---|---|---|---|
| paper β, all | −0.36 ± 0.11 | −0.27 ± 0.10 | −0.55 ± 0.11 | −0.39 ± 0.06 |
| excluding "LSP-only" stars (no pulsation period; in the catalogue through the LSP alone) | −0.36 ± 0.14 | −0.26 ± 0.12 | −0.67 ± 0.13 | −0.42 ± 0.07 |
| only stars with A_puls ≥ 0.01 mag | −0.40 ± 0.15 | −0.24 ± 0.12 | −0.82 ± 0.14 | −0.47 ± 0.08 |
| only stars with A_puls ≥ 0.02 mag | −0.11 ± 0.17 | +0.09 ± 0.16 | −0.46 ± 0.17 | −0.14 ± 0.10 |
| P(star is LSP-only) vs [Fe/H] | −0.27 ± 0.13 | −0.19 ± 0.12 | −0.23 ± 0.12 | −0.23 ± 0.07 |

- The stars that enter the catalogue only through their LSP (582, 296 and 656 of them) are not what creates the effect: removing them leaves β unchanged.
- The effect is carried by giants whose pulsation amplitude is below about 0.02 mag. Among more strongly pulsating giants it is weak or reversed. That is where detection of a secondary LSP is hardest for metal-poor stars, so the two readings cannot be separated.
- For the paper, the claim should be limited to "giants with small pulsation amplitudes", and Q5 should be reported as a limitation.
