# Pre-registration, round 9 (written after round 8, before any round-9 computation)

Known: round 8 did NOT replicate the within-GC bias with Gaia DR4 GSP-Spec (+0.07 ± 0.13; good flags +0.32 ± 0.18);
4-system meta −0.15 ± 0.06 (z = −2.4) → H18 "suggestive" only. DR4 GSP-Phot (XP-based) −0.12 ± 0.07.
At fixed M_Ks and colour the field slope differs by survey: GALAH −0.07, DR19 −0.37, APOGEE −0.49 (round 4/6), while the GC
gives +0.06 ± 0.08. So the GC agrees with GALAH (optical) but not with the two H-band ASPCAP-type surveys.
Not computed by anyone: field slopes for the SAME stars with metallicities from other measurement systems.

## H26 The remaining field–cluster gap is specific to the H-band survey metallicities (APOGEE DR17, SDSS-V DR19)
For each field survey (stars with A_puls > 0; residualised on M_Ks bins and (BP−RP)_0), slope of log A_puls on [Fe/H]
using (a) the survey's own [Fe/H], (b) Andrae+2023 XP [M/H], (c) Gaia DR4 GSP-Spec mh_gspspec — each on the subset of stars
that has both (a) and the alternative; paired bootstrap (1,000) for the difference.
Predictions if H26 holds: for DR19 AND APOGEE, slope(b) and slope(c) are each less negative than slope(a) by ≥ 0.15 with
the paired difference ≥ 2σ; and slope(b), slope(c) lie within 2σ of the GC value +0.06 ± 0.08 or are ≥ −0.15.
For GALAH no change is predicted (|difference| < 0.15).
Refuted if, for DR19 and APOGEE, both alternative slopes are as negative as the survey slope (difference < 1σ) or more
negative.
Caveat: errors in the alternative metallicities attenuate slopes toward zero (regression dilution), which by itself makes
(b) and (c) less negative. As a control, the ratio of attenuation is estimated from GALAH, where H26 predicts no real change:
the H26 test is also reported after dividing each alternative slope by its GALAH attenuation factor
(slope_alt/slope_own in GALAH, if that is between 0.2 and 1.5; otherwise the control is "not usable").
## Discovery rule
Hypothesis-level tests: 21 + 1 = 22 → Bonferroni |z| > 3.31.
