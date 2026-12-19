# Pre-registration: why does pulsation amplitude rise with [Fe/H] in globular clusters but fall in the field?

Written 2026-12-19 ~04:40 UTC, BEFORE any of the variant computations below were run. Freeze record: PREREG_FREEZE.txt
(sha256 of this file + UTC time). Work folder: /mnt/project-files/lsp-gc/. Nothing is written to lsp-v4/, lsp-theory/ or
any existing branch.

## 0. What is already known (NOT blind)
- GC (v4 T7, `audit/referee5/t7_gc.py`): d log10 A_puls / d[Fe/H] = +0.61 ± 0.07 (A_puls > 0, 284 stars, 88 clusters,
  M_RP bins, cluster bootstrap). v4 text also quotes +0.71 ± 0.07 for non-LSP variables (dominant amplitude, older def.).
- Field (`x_field_apuls.py`): GALAH −0.07, DR19 (no flags) −0.36 (A_puls > 0, M_Ks bins). lsp-theory P2: −0.178 ± 0.015.
- lsp-theory Q3: [O/Fe] coefficient on log A_puls in the field = −0.18 ± 0.06 (alpha-rich stars pulsate LESS). This is
  known before writing H3b below; H3b is therefore not blind and is expected to fail.
- v4: fraction of cluster members with score_lpv ≥ 3 is flat in [Fe/H]; within-cluster XP metallicities of LPVs fall with
  amplitude (−0.23 ± 0.09 dex per dex in log A, non-LSP, [Fe/H] > −1.5 clusters).
None of the variants V1–V10 below has been computed by anyone (checked: not in repo audit/, lsp-theory/, lsp-v4/).

## 1. Common definitions
- A_puls: largest G-band semi-amplitude among DR4 Fourier fundamentals outside the Eq. 10 LSP region (t_common.apuls).
  k* = index of that component. A_RP, A_BP, A_RV = amplitude of component k* in model_rp/bp/rv_amplitude (same array
  layout as model_phot_frequency; if the layout turns out different, the deviation is recorded and the band test uses the
  component whose frequency matches k*).
- GC sample: exactly the t7_gc.py selection (member, not ellipsoidal, finite [Fe/H] (Harris 1996/2010), M_RP < −2,
  score_lpv ≥ 3, DR4 Fourier model), then A_puls > 0.
- Field sample: GALAH DR4 (h03_sample, 1,399) and SDSS-V DR19 new stars without flags (3,112; GALAH duplicates removed),
  DR4 Fourier models, A_puls > 0 — as in x_field_apuls.py. [Fe/H] column FE.
- Statistic δ = OLS slope of log10 A on [Fe/H] with luminosity-bin dummies. GC: bins as t7 (lum_bins(M_RP, 0.5, −5, −2,
  min_count 15)); field: M_Ks bins of 0.25 mag (t_common.EDGES). Uncertainty: GC bootstrap by cluster (1,000), field
  bootstrap by star (1,000); field combined = inverse-variance mean of GALAH and DR19 (δ_F).
- Δ = δ_GC − δ_F (the "reversal"). For a variant v: R_v = 1 − Δ_v / Δ_base, where Δ_base uses the same subset of stars.
  σ(Δ) from the two bootstraps in quadrature.
- Generic verdict per variant unless a hypothesis states otherwise:
  MAIN CAUSE if R ≥ 0.5 AND Δ_v is within 2σ of 0; PARTIAL if 0.2 ≤ R < 0.5 (or R ≥ 0.5 with Δ_v still > 2σ);
  NOT A CAUSE if R < 0.2 (including R < 0, i.e. the variant widens the gap).
- About 15 variants are run, so one spurious 2σ result is expected; no single variant is read alone.
- No search over cuts: only the variants listed here. Anything else is labelled exploratory.

## 2. Candidate explanations, predictions, and what would refute them

H1 Different luminosity scale. GC stars are binned in M_RP, field stars in M_Ks. At fixed M_RP a metal-rich (redder) giant
is brighter in K and closer to the tip, so it pulsates more strongly.
- V1a: GC binned in M_Ks (2MASS Ks via Gaia DR3 best neighbour; dist & E(B−V) from the member table / Harris;
  A_Ks = 0.36 E(B−V); 0.5-mag bins, min 15 per bin).  V1b: field binned in M_RP (DR3 G_RP, parallax distance,
  A_RP = 1.83 E(B−V) as for the GC; 0.5-mag bins).
- Prediction if H1 is the main cause: R ≥ 0.5 in both V1a (K vs K) and V1b (RP vs RP).
- Refuted if R < 0.2 in both. My prior expectation: PARTIAL (R ≈ 0.2–0.4).

H2 Band / TiO. G-band amplitudes of cool giants are inflated by TiO; metal-rich giants are cooler and have more TiO.
- V2a: A_RP instead of A_G (both samples). V2b: A_BP (descriptive: TiO is strongest in BP, so H2 predicts
  Δ_BP > Δ_G > Δ_RP). V2c: intrinsic colour (BP−RP)_0 added as covariate (GC: bp_rp0; field: DR3 BP−RP − 1.34 E(B−V)).
  V2d: A_RV (descriptive only, if ≥ 30 GC stars have it).
- Main cause if R(V2a) ≥ 0.5 (band) or R(V2c) ≥ 0.5 (temperature). Refuted (band) if R(V2a) < 0.2 and the BP/G/RP
  ordering does not hold. Prior: NOT A CAUSE for the band; temperature PARTIAL.

H3 Stellar mass / age. Amplitude grows as envelope mass falls. In the field, metal-poor giants are older and lighter; in
GCs (all old) metal-rich clusters lose more mass on the RGB (Tailo+2020), so their giants are lighter. One mass rule
could then give opposite metallicity trends.
- V3a: GC with Tailo+2020 tip mass (m_tip_1g) as covariate, compared with the baseline on the same clusters.
  Main cause if the [Fe/H] slope falls by ≥ 50% AND the m_tip coefficient is negative at ≥ 2σ. Refuted if the m_tip
  coefficient is ≥ 0 or the slope changes by < 1σ. If |r(m_tip, [Fe/H])| > 0.8 the verdict is "not separable".
- V3b: field with [O/Fe] as covariate (GALAH o_fe with flag_o_fe = 0; DR19 o_h − fe_h). H3 predicts δ_F moves up
  (toward the GC) by ≥ 0.1. Not blind (see 0); expected to fail.

H4 Multiple populations / helium. Massive clusters host He-rich second generations, which reach the AGB with lower mass.
- V4a: GC with cluster absolute magnitude M_V,t (Harris) as covariate. V4b: drop ω Cen, M54, NGC 2808, NGC 6388,
  NGC 6441, Terzan 5.
- Main cause if R ≥ 0.5 in either; refuted if R < 0.2 in both. Prior: NOT A CAUSE.

H5 Evolutionary stage (distance below the RGB tip). The K-band tip brightens with [Fe/H]; at fixed absolute magnitude
metal-poor stars sit closer to the tip in GCs but are compared over a wider luminosity range in the field.
- V5: both samples binned in ΔK_tip = M_Ks − M_Ks,tip with M_Ks,tip = −6.97 − 0.59 [Fe/H] (Valenti+2004-type
  calibration; field uses its own [Fe/H]); 0.5-mag bins (GC) and 0.25-mag bins (field).
- Generic verdict. Prior: PARTIAL.

H6 Detection / catalogue selection. Quiet metal-poor cluster LPVs may be missing (period-less score 1), which could bias
the GC amplitudes. NOTE: losing quiet metal-poor stars would raise their mean amplitude and so make δ_GC LESS positive, so
this mechanism cannot by itself create a positive slope; the test checks that.
- V6a: both samples A_puls ≥ 0.02; V6b: A_puls ≥ 0.05; V6c: GC with score_lpv ≥ 2.
- Selection is the cause of the positive GC slope only if δ_GC(V6b) ≤ +0.1 (truncation is expected to attenuate the
  slope, so a positive slope at ≥ 2σ above the cut refutes H6). Prior: refuted.

H7 Metallicity measurement. (a) Scale: cluster [Fe/H] (Harris) vs spectroscopic field [Fe/H]. A monotonic rescaling
cannot reverse a sign, so (a) is refuted a priori unless the two scales are anti-correlated (they are not).
(b) Variability bias in field [Fe/H]: if strongly pulsating giants are measured too metal-poor (FE_meas = FE_true + b·logA),
the field slope is pushed negative. V7: solve, from the observed field var([Fe/H]), var(log A) and cov, for the bias b*
that turns a true slope equal to δ_GC into the observed δ_F (per survey). Verdict: "possible" if |b*| ≤ 0.3 dex per dex
(the within-GC XP measurement is −0.23 ± 0.09), "implausible" if |b*| > 0.5 or no real solution. Prior: implausible.

H8 Crowding, extinction, distance. Metal-rich GCs are mostly bulge clusters: crowded, reddened, distant.
- V8a: drop stars within 1 half-light radius (Harris r_h). V8b: drop clusters with E(B−V) > 0.4.
  V8c: add log10 distance, E(B−V) and log10 phot_g_n_obs as covariates.
- Main cause if R ≥ 0.5 in any of the three; refuted if R < 0.2 in all three. Prior: NOT A CAUSE.

H9 Metallicity range (non-monotonic relation). GCs cover mostly [Fe/H] < −1, the field mostly > −1. A curve that rises at
low [Fe/H] and falls at high [Fe/H] gives both signs.
- V9: both samples restricted to −1.3 ≤ [Fe/H] ≤ −0.4. H9 predicts Δ_V9 within 2σ of 0 (generic verdict with R).
  Descriptive: binned mean residual log A vs [Fe/H] for both samples on one figure.
- Prior: PARTIAL (field stars in this range are few).

H10 Luminosity range. Field LPVs extend far above the GC range (to M_Ks ≈ −9); GC LPVs are fainter giants.
- V10: field restricted to −5 < M_RP < −2 (same range as the GC sample), M_RP bins. H10 predicts δ_F(V10) ≥ 0.
  Refuted if δ_F(V10) < 0 at ≥ 2σ. Prior: refuted or too few stars.

## 3. Reporting
All variants are reported with numbers, whether they support or refute. If a variant cannot be computed (data missing,
< 30 stars, failed fit), it is reported as "not computed" with the reason. Overall conclusion = the set of hypotheses with
MAIN CAUSE or PARTIAL verdicts; if none, the reversal stays unexplained. Outputs: results/*.json, REPORT_ja.md, HANDOFF.md.
