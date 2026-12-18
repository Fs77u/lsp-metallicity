# Result: Gaia DR4 search for terrestrial giant-impact afterglows around K/M dwarfs

Status: search executed 2026-12-17/18 following `preregistration.md` (commit 2227e02) and
`thresholds.md` (commit 8f28f90). Deviations are listed in Sect. 5.

## 1. Answer

**No gold candidate was found.** None of the 5,428 inspected stars meets all the pre-registered tests:
template shape, the colour test ("redder when brighter") and a mid-infrared excess from NEOWISE.
Per the decision rule (n_gold = 0, N_exp < 3), the result is an upper limit, not a test of Tanna et al. (2026, T26).

| quantity | value |
|---|---|
| Expected gold detections under T26 assumptions | 0.005 |
| Effective exposure (gold level) | 4.2e6 star-years |
| 90% upper limit on the impact rate (gold level) | R90 = 5.5e-7 per K/M dwarf per year |
| Same limit per planetary system (T26: 1% of stars host one) | 5.5e-5 per system per year (one impact per ~18,000 yr) |
| T26 rate | 1.1e-9 per star per year, about 500 times below our limit |

The limit is far too weak to constrain T26, as expected from the pre-search calculation.
The more useful result is quantitative: **under T26's own assumptions, Gaia DR4 should yield about 0.1 detectable afterglows
(peak at least 3 sigma in G), not 0 to 13.** Only about 0.005 of these would pass a full shape, colour and IR verification.

## 2. What was done (numbers at each stage)

| stage | stars |
|---|---|
| Population (K/M dwarfs, G<19, plx/err>5, CMD cut) | about 6e7 |
| In `vari_summary`, passing the S1 server cut and the population cut (all 128 sky slices) | 2,211,956 scored |
| Top 5000 by the impact-likeness score (threshold 0.9676), the provisional top 5000 before the Galactic-centre slices, and 446 Gaia alerts on dwarf-like stars | 5,743 light curves |
| S4 template (impact model beats constant, linear, quadratic, sinusoid and dip by dBIC>10) | 1,797 |
| V1 cleaned S4 (low-S/N transits and isolated 5-sigma outliers removed) | 1,557 |
| V2 rise-time test (fast rise not rejected in favour of a resolved slow rise) | 1,258 |
| S5 not "bluer when brighter" | 1,117 |
| S5 "redder when brighter" at 2 sigma, before vetoes | 34 (none among the 315 Galactic-centre additions) |
| S6 vetoes (microlensing table, CV/AGN/SN class, brighter neighbour within 2", ipd multi-peak), run on the first 5,428 | 891 of 1,019 |
| S5 "redder when brighter" at 2 sigma | 27 |
| S7 NEOWISE pass | **0** (tested 13: weak 11, fail 2; untested 14; `data/candidates_redder.csv`) |

Most real stars that pass the S4 shape test are not afterglows: they are ordinary variables with red-noise light curves,
where any one-sided excursion is better fit by a decaying step than by the simple alternatives.
The colour test does most of the discrimination. Among Gaia alerts on dwarf-like stars (mostly CVs and YSOs),
"bluer" outnumbers "redder" by 19 to 2.

## 3. The two stars closest to the prediction

Only two of the 27 "redder" stars have colour ratios inside the blackbody band predicted for a 2,300 to 3,000 K remnant
(BP/G 0.26 to 0.81, RP/G 1.04 to 1.26, within 2 sigma). Most of the others have RP/G > 2,
which no single-temperature remnant can produce (a blending or RP-only artefact is more likely).

* **Gaia DR4 619903010769230080** (G=15.3, BP-RP=2.6, 138 pc, an M dwarf). The flux jumps 0.3 mag at two separate epochs,
  92 days apart, with a return to baseline in between. The G flux-over-error drops at the bright epochs.
  This is episodic, not one decaying event, and looks like scan-angle-dependent blending or flaring.
  NEOWISE shows no excess (W1/G ratio -0.05 +- 0.26, against a predicted 1.5 or more). **Rejected.**
* **Gaia DR4 5869815122099902208** (G=16.5, BP-RP=1.29, about 1.4 kpc, Galactic latitude about +3 deg).
  The rise is unresolved inside a 44-day gap, and RP rises more than G, which rises more than BP, as predicted.
  However, the event rests on one six-transit sequence plus one later visit, the light curve has other isolated outliers,
  the region is crowded and RUWE is 1.2. NEOWISE (6" cone, 22 visits) gives W1/G = 1.47 +- 0.68:
  the right direction and size for a remnant, but only 2.2 sigma (S7 needs 3), so "weak".
  **Not a candidate. Listed as the most impact-like light curve, worth a look only if better data appear.**

The star that first passed every formal test (Gaia DR4 5895077466894907904) has a resolved 80-day rise followed by a fall
(figure `figs/cand_5895077466894907904.png`). This is the shape of a microlensing event or of an ordinary brightening,
not of an impact. It prompted the V2 rise-time test (Sect. 5).

## 4. Detection efficiency (injection-recovery)

From 20,000 simulated T26 impacts on real population hosts, with real Gaia cadences and noise
(`scripts/final_eff.py`, `data/final_eff.csv`):

| stage | efficiency per impact | N_exp (T26) |
|---|---|---|
| detectable (peak >= 3 sigma) | 0.25 | 0.11 |
| S4 | 0.16 | 0.07 |
| S1 cut, top-5000 score, S4, inclusion in `vari_summary`, V2, S6 | 0.050 | 0.021 |
| + redder (S5) | 0.016 | 0.007 |
| gold (+ NEOWISE 3 sigma) | 0.011 | 0.005 |

The efficiency includes the window W = (DR4 span) + 5 t_half during which an impact leaves a signal.
Inclusion in `vari_summary` uses the measured model (fraction included versus excess scatter).
All 128 sky slices were searched (the dense Galactic-centre slices 74 and 75 arrived last and added 315 stars to the top 5000).

## 5. Deviations from the pre-registration (all decided after seeing light curves; all applied identically to injections)

1. **V1 cleaning.** Transits with flux_over_error < 0.3 x median were dropped, as were isolated points more than 5 sigma from the other transits within 3 days.
   The pre-registered S4 used every transit, so single bad transits produced false "impacts".
2. **V2 rise-time test.** Added model M6, which has the same decay but a resolved exponential rise (t_r = 20 to 640 d).
   A star fails if BIC(M6) < BIC(M5) - 10. On 1,800 injected S4-passing impacts, the loss is 1.7%.
3. **V3 robust colour.** BP and RP amplitudes are now fitted with iterative 4-sigma MAD clipping, because single XP outliers drove S5.
4. **NEOWISE radius.** The pre-registered 3" cone returned almost no NEOWISE data for several crowded-field stars.
   Stars left "untested" were re-queried with a 6" cone (`data/ir6_results.parquet`).
5. **S8 (ZTF)** was not run because no star reached gold.
6. **Galactic-centre slices.** Slices 74 and 75 (5.9M `vari_summary` rows) were scored on `vari_summary` features first, and only stars with score > 0.95 were joined to `gaia_source` (`scripts/score_gc.py`). This is exact for the top-5000 selection because the score uses only `vari_summary` columns.
7. **Side result.** Gaia DR4 5895077466894907904 is fitted well by a point-lens microlensing curve (peak 2019-03, t_E about 210 d with strong blend degeneracy, nearly achromatic). It is not in `vari_microlensing` or `science_alerts`, but the Gaia classifier gives prob_microlensing = 0.98. Whether other surveys know it was not checked, because SIMBAD was down.

## 6. Interpretation

* T26's "0 to 13 in DR4" is optimistic by about two orders of magnitude for a verified detection.
  Even counting every impact bright enough to rise 3 sigma above the noise, the expectation is about 0.1.
  The likely reason is that T26's count assumes impacts across all Gaia stars are seen if bright enough,
  without dilution by the host, Gaia's sparse sampling, or the need to tell the signal apart from ordinary variability.
* A search of this kind becomes informative only with denser sampling (LSST/Rubin) or a mid-IR survey,
  where the remnant-to-star contrast is 1.5 to 13 times larger than in G.

## 7. Files

* `scripts/analyze_lc.py` (S4, S5), `scripts/vet.py` and `scripts/run_vet.py` (V1 to V3),
  `scripts/vet_inj.py` (V2 loss), `scripts/s6s7.py` (S6, S7), `scripts/final_eff.py` (efficiency and limit),
  `scripts/fig_cand.py` (figures).
* `data/candidates_redder.csv` lists the 27 "redder" stars with their test results.
