# PREREG4 — round 3: is the "metal-poor giants are more variable" relation an LSP effect or general?

Written 2026-12-19 after PREREG3 R2 in GALAH (d log sigma_G/d[Fe/H] = −0.109 ± 0.007, giants with M_Ks < −4.5) and before any number
below was computed. Frozen by sha256 + time in PREREG4_FREEZE.txt. Multiple-testing family: K becomes 13 (adds R4, R5, R6);
discovery level two-sided p < 0.05/13 = 0.0038 (|z| > 2.89) plus same-sign replication at one-sided p < 0.05.

## Idea
If the catalogue-free relation comes from LSPs (and large-amplitude pulsation), it should fade in giants fainter than the luminosities
where LSPs live (LSPs are common only near and above the RGB tip region, M_Ks < ~ −4.5 to −5). If it is a general property of red
giants (granulation, small-amplitude oscillations, or a measurement effect tied to colour), it should be there at all luminosities.

## Samples
- GALAH (discovery): all giants with the PREREG1 quality cuts (flag_sp=0, flag_fe_h=0, snr_px_ccd3>=30, logg<2, 3200<=Teff<=4500,
  not C-rich, plx/err>5) WITHOUT the M_Ks < −4.5 cut, joined to DR4 gaia_source (already downloaded for these 44,721 ids).
- X (replication): PREREG3 sample X before its M_Ks cut (all M_Ks), same exclusions (MC regions, GALAH stars), up to 300,000 random stars.

## Tests (OLS, HC1 errors; covariates: M_Ks bins 0.25 mag + G + G^2 + log10 n_obs, as R2)
- R4 (MAIN of this round): slope of log10 sigma_G on [Fe/H] in the bin −4.5 <= M_Ks < −3.5 (fainter than the PREREG1 universe).
  Rule: GALAH z < −2.89 and X z < −1.645 → "general (not only LSP giants)"; GALAH |z| < 1 → "confined to luminous giants";
  else gray. Also reported (descriptive): the slope in the bins [−3.5,−2.5), [−5.5,−4.5), [−6.5,−5.5), < −6.5.
- R5: R2 (M_Ks < −4.5) with Teff (survey Teff) and BP−RP added as covariates. Prediction: slope stays negative. Rule as above.
- R6 (light curves, PREREG2 data, run with the C-tests at 06:15 UTC): coherence = Lomb–Scargle peak power of the first period
  (0 for stars with no significant period is NOT used; only usable stars), regressed on [Fe/H] + M_Ks bins + log10(residual-free
  rms of the light curve). Discovery ASAS-SN, replication Gaia epoch (same stars, independent instrument; stated as a weaker kind of
  replication). Prediction (to explain E1: at fixed sigma_G metal-poor giants are catalogued more often): coherence decreases with
  [Fe/H]. Rule: ASAS-SN z < −2.89 and Gaia z < −1.645 → "metal-poor giants vary more regularly".
