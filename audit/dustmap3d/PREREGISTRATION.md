# Pre-registration: replacing the home-made 3-D extinction (second external referee report, point 7)

Written 2026-12-19, before any β with the new extinction values was computed.

## What was checked before writing (coverage only, no β)
- Edenhofer et al. (2024) 3-D dust map (Zenodo 8187943) reaches 1.25 kpc (main map) and 2 kpc (the auxiliary
  "less data but 2 kpc" reconstruction). Fraction of stars inside 2 kpc: APOGEE DR17 main sample 0 % (median distance
  8.2 kpc, 31 % at |b| < 5°); XP wide sample 1.9 % (8 % inside 3 kpc). Edenhofer alone therefore cannot replace the
  extinction for the samples of the paper.
- Gaia DR4 TGE is a 2-D total-column map built from GSP-Phot A0 of distant giants; it is neither 3-D nor independent of
  GSP-Phot, so it is not used.
- Baseline extinctions used in the paper: APOGEE = AK_TARG (RJCE, from the star's own H−[4.5] colour); GALAH = a_ks from
  the GALAH DR4 catalogue; SDSS-V DR19 and the XP wide sample = the home-made map (A_K = 0.078 × A0_map, from
  GSP-Phot A0 of all stars averaged in nside-32 pixels × 0.1 dex distance bins), DR19 falling back to 0.31 E(B−V).

## Extinction variants (A_Ks per star)
- **E0 (paper)**: as above.
- **ED (Edenhofer)**: integrated Edenhofer extinction at the star's distance (1/ϖ), main map for d ≤ 1.25 kpc,
  2-kpc map for 1.25 < d ≤ 2 kpc. A_Ks = 0.078 × 2.8 × E_ZGR23 (A_V ≈ 2.8 E, keeping the paper's A_K/A_V = 0.078).
  Only for stars with d ≤ 2 kpc.
- **MA (Marshall+2006)**: A_Ks from the 2MASS-giant 3-D model (J/A+A/453/635), |l| ≤ 100°, |b| ≤ 10°, linear
  interpolation in distance (0 at d = 0; last bin value beyond the last bin). Only inside its footprint.
- **PL (Planck dust column + dust layer)**: E(B−V)_Planck (Planck 2013 thermal-dust model, nside 2048) ×
  (1 − exp(−d|sin b|/125 pc)); A_Ks = 0.078 × 3.1 × E(B−V). Whole sky. Independent of Gaia and of stellar colours.
- **IND (primary, independent composite)**: ED where d ≤ 2 kpc; else MA inside the Marshall footprint; else PL.
- Brackets: **Z** A_Ks = 0; **TOT** full Planck column (no layer factor), an upper bound for every star.
- Conversion sensitivity: IND with all A_Ks × 1.44 (A_K/A_V = 0.112, Schlafly & Finkbeiner 2011 ratio).

## Samples and model
Unchanged from the audit: APOGEE DR17 main sample (base_cuts, 2,723 stars with AK_TARG); GALAH DR4 sample of
audit/followup3; SDSS-V DR19 new stars without quality flags (audit/followup4, 3,112); XP wide sample (poe5, RV, not
bulge; a06_xp_spatial.py: covariates G and log n_obs, M_Ks < −3). Logit of lsp_dom on metallicity with 0.25-mag M_Ks
bins. The M_Ks cut (−4.5, −3 for XP) is re-applied with each variant's M_Ks (so sample membership can change).
Combined spectroscopic value = inverse-variance weighted mean of the three surveys.
If GALAH or DR19 tables cannot be rebuilt, the test runs on the others and says so.

## Rules (primary = IND)
- **"Extinction map does not drive the effect"**: combined spectroscopic β(IND) < 0 at ≥ 3σ, and both the combined
  and the XP β move by less than 1 baseline SE.
- **"Map-sensitive"**: combined β(IND) consistent with 0 (|z| < 2) or a shift > 2 baseline SE in combined or XP.
- Otherwise **grey**.
Secondary (descriptive): ED, MA subsets compared with E0 on the same stars; PL, Z, TOT, ×1.44 on full samples;
correlation of (A_K,IND − A_K,E0) with metallicity and with LSP status.
