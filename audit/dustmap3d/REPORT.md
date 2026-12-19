# Replacing the home-made 3-D extinction: result (second referee report, point 7)

Pre-registration: `PREREGISTRATION.md` (commit 92ed919, written before any β with new extinctions).
Verdict by the pre-registered rule: **"extinction map does not drive the effect"**.

## Coverage (why Edenhofer alone cannot be used)
Edenhofer et al. (2024) reaches 1.25 kpc (main) / 2 kpc (auxiliary map). Stars of the pre-cut samples inside 2 kpc:
APOGEE 0.07 %, DR19 0.7 %, GALAH 7 %, XP 1.9 %. The primary composite IND therefore uses Edenhofer where it exists,
Marshall et al. (2006) in the inner plane (|l| ≤ 100°, |b| ≤ 10°) and the Planck 2013 dust column with a 125-pc dust
layer elsewhere. IND sources (pre-cut): APOGEE ED 2 / MA 698 / PL 2,087; GALAH 101 / 205 / 1,119; DR19 21 / 792 / 2,299;
XP 3,238 / 109,082 / 62,861. None of these depends on Gaia GSP-Phot.

## Baseline reproduced exactly
APOGEE −0.359 ± 0.115 (2,723), GALAH −0.273 ± 0.102 (1,399), DR19 new/no-flag −0.548 ± 0.105 (3,112),
combined spectroscopic −0.392 ± 0.062, XP −0.441 ± 0.016 (174,290).

## β per extinction variant (M_Ks cut re-applied per variant)
| variant | APOGEE | GALAH | DR19 | combined spectroscopic | XP |
|---|---|---|---|---|---|
| E0 paper | −0.359 ± 0.115 | −0.273 ± 0.102 | −0.548 ± 0.105 | −0.392 ± 0.062 | −0.441 ± 0.016 |
| **IND (primary)** | −0.345 ± 0.110 | −0.269 ± 0.102 | −0.544 ± 0.105 | **−0.385 ± 0.061 (6.3σ)** | **−0.438 ± 0.016** |
| PL Planck + layer | −0.339 ± 0.110 | −0.270 ± 0.102 | −0.544 ± 0.105 | −0.383 ± 0.061 | −0.434 ± 0.016 |
| TOT full Planck column | −0.324 ± 0.110 | −0.268 ± 0.102 | −0.542 ± 0.105 | −0.378 ± 0.061 | −0.430 ± 0.016 |
| Z (A_K = 0) | −0.338 ± 0.111 | −0.249 ± 0.102 | −0.541 ± 0.106 | −0.374 ± 0.061 | −0.445 ± 0.016 |
| IND × 1.44 | −0.340 ± 0.110 | −0.280 ± 0.102 | −0.538 ± 0.105 | −0.385 ± 0.061 | −0.436 ± 0.016 |

Rule: combined z(IND) = −6.3; shift combined 0.11 SE, XP 0.22 SE (< 1 SE required) → pass.
Same stars in E0 and IND: combined −0.384 → −0.393, XP −0.441 → −0.437.

## Why it does not matter
The extinction difference IND − E0 is the same for LSP and non-LSP stars to ≤ 0.01 mag (medians: APOGEE −0.148 / −0.157,
GALAH −0.027 / −0.030, DR19 −0.038 / −0.038, XP −0.005 / −0.004 mag) and correlates only weakly with metallicity
(|r| ≤ 0.2). Changing A_K moves stars between 0.25-mag luminosity bins nearly at random with respect to LSP status, so
β barely moves; even the two extremes (no correction, full Planck column) stay within 0.3 SE of the paper.
Side result: the map-based A_K are lower than APOGEE AK_TARG by a median 0.15 mag (consistent with the known
over-estimate of AK_TARG for cool stars, audit/followup), yet APOGEE β is unchanged.

## Secondary (descriptive)
- Edenhofer-covered stars (d ≤ 2 kpc): XP −0.97 ± 0.18 (3,209) with either extinction; GALAH +0.52 ± 0.56 (100) /
  +0.39 ± 0.54 with Edenhofer (too few stars).
- Marshall footprint (inner plane): XP −0.394 ± 0.021 (E0) vs −0.393 ± 0.021 (Marshall); spectroscopic combined
  −0.21 ± 0.13 (E0) vs −0.17 ± 0.13 (Marshall). The inner-plane spectroscopic subset is weaker whatever the
  extinction (GALAH +0.24 ± 0.25 there); this is a property of the subset, not of the map, and is reported for
  completeness.

## Deviations and limits
- DR19: the shared sample is the 3,112 stars already cut at M_Ks < −4.5 with the paper's extinction, so stars that
  would newly enter with lower A_K are not included (membership can only shrink: 3,088–3,109).
- APOGEE uses the stage-4 table (2,723 stars, as pre-registered) rather than the fresh build (2,724).
- A_Ks/A_V = 0.078 and A_V = 2.8 E (Edenhofer), 3.1 E(B−V) (Planck) are fixed conversions; the ×1.44 variant covers
  a different A_K/A_V.

## Reproduce
```
python d00_samples.py S/ stage4_apogee_stars.parquet stage3_stars.parquet kinematics_gaia.parquet galah.parquet galah_lpv.parquet dr19_precut.parquet
python d01_extinction.py S/<name>.parquet S/<name>_ext.parquet mean_and_std_healpix.fits validation_with_less_data_but_2kpc_mean_and_std_healpix.fits planck_ebv.npy marshall.tsv
python d03_beta.py S/ results.json ; python d04_figure.py results.json fig_dustmap.png
```
Edenhofer: zenodo.org/records/8187943 (3.3 + 4.1 GB). Planck: IRSA HFI_CompMap_ThermalDustModel_2048_R1.20.fits
(1.6 GB, EBV column, NESTED). Marshall: CfA VizieR J/A+A/453/635/table1. DR19 pre-cut table: from
/mnt/project-files/audit/samples/dr19_new_noflag_with_aspcap.parquet with AK0 = K + 5 log10(ϖ/100) − M_Ks.
