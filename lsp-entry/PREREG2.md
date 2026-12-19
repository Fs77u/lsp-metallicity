# PREREG2 — LSPs found from light curves without the Gaia catalogue (ASAS-SN V; Gaia DR4 epoch G)

Written 2026-12-19 ~04:38 UTC, before any light curve was analysed. Frozen by the sha256 + time in PREREG_FREEZE.txt.
Downloads in progress (random order, so a partial set is a random subset): ASAS-SN Photometry Database V light curves (nearest
source within 15"), Gaia DR4 epoch G photometry, for every star of the PREREG1 universe U (10,487 GALAH giants).

## Light-curve pipeline (identical for every star; fixed now)
1. Clean: finite values; ASAS-SN: mag_err <= 0.10, drop flagged/upper-limit rows if a flag column exists, subtract per-camera
   median (camera column if present); Gaia: g_flux_over_error > 20. Two passes of 5-sigma clipping about the median (sigma = 1.4826 MAD).
   Usable if >= 60 epochs (ASAS-SN) or >= 40 (Gaia) and time span >= 1000 d.
2. Generalized Lomb–Scargle (astropy, with errors, 1 term), frequency grid 1/2000 to 1/10 per day, 10 samples per peak.
   Iterative prewhitening up to 3 periods; a period counts only if its false-alarm probability (Baluev) < 1e-3 and it is not within
   2% of 1 yr, 1/2 yr or a 1-yr alias (|1/P − k/365.25| < 0.0005 d^-1, k=1,2) of an earlier period.
3. Semi-amplitude from the sinusoid fit. Dominant period = significant period with the largest semi-amplitude.
4. LSP-dominant (main) = dominant period satisfies the paper's Eq. 10 with f=1, A < 0.35 and A < 1e-7 P^2.5 (Gaia G).
   ASAS-SN V amplitudes are larger than G; the V boundary is fixed now at 1.5 × the G boundary (A_V < 0.5 and A_V < 1.5e-7 P^2.5).
   Non-variables (no significant period) count as not LSP-dominant.
5. Sanity check allowed before any [Fe/H] slope is computed: agreement of the classification with the DR4 catalogue labels for
   catalogued stars. A pipeline bug found there may be fixed; any fix is recorded in RESULTS. No change after the first slope.

## Tests (each done separately for ASAS-SN = MAIN, truly external; and Gaia epoch = SECONDARY, same photometry as the catalogue)
All: logit with M_Ks bins (0.25 mag) + [Fe/H]; SE from the logit (and 300-sample bootstrap for the main number).
- C1 (MAIN): P(LSP-dominant | giant) over all usable giants of U, catalogued or not.
- C2: P(LSP-dominant | significant variable in this survey) (paper-like estimand, selection by own detection, not by DR4 entry).
- C3 (equal sensitivity): keep stars whose amplitude detection limit 3*sigma_res*sqrt(2/N) is < 0.02 mag (ASAS-SN) / 0.01 mag (Gaia),
  and count an LSP only if its semi-amplitude >= 0.03 mag (V) / 0.02 mag (G).
- C4 (descriptive): C1 restricted to giants NOT in the DR4 LPV catalogue (score>=3).
Rule for C1, C2, C3: beta < 0 at >= 2 sigma → "association seen without the Gaia catalogue"; |beta| < 1 sigma → "not seen";
otherwise "gray". Headline verdict = ASAS-SN C1 (and C3 reported beside it). Also reported: catalogue-based P(LSP-dominant LPV | giant)
in exactly the same stars, for comparison.
Variants reported, not used for the verdict: Eq. 10 with f = 0.5 and 2; period-ratio definition (two significant periods with ratio 4–15).

## Optional (if time and data allow; labelled as such): ZTF (IRSA) for giants with dec > −28 and G > 12.5, same pipeline, C1 only.
OGLE: the bright GALAH giants are mostly saturated in OGLE (I < ~12), so OGLE is not expected to give a usable test; if used, only
a descriptive cross-match.
