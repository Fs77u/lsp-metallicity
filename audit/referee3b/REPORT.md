# Referee round 3b: checks requested by the second external referee report (verdict "reject")

Pre-registration: `PREREGISTRATION.md` (commit 862617d, pushed before S1–S7 were computed; S3's main number existed already, see there).
Scripts: `s0_fetch.py` (DR4 chemical_type, XP for cluster members), `s_round2.py` (S1–S7), `s_explore.py` (exploratory, not
pre-registered). Results: `results/s.json`, `results/explore.json`.

| check | verdict by rule | result |
|---|---|---|
| S1 paired APOGEE vs XP, same 2,541 stars | **differ** | XP − APOGEE = −0.168 ± 0.051 (z = −3.3, p = 0.001); r = 0.92. The referee is right. |
| S2 stars without XP; influence | **not driven by a few influential stars** | without XP (183): β = +0.91 ± 0.46; with XP: −0.50 ± 0.12; top-1% DFBETA removed (28 stars): −0.56 ± 0.12 |
| S3 GC [Fe/H] ≤ −1.5 (not blind) | descriptive | δ = −0.063 ± 0.074 (74 stars, 15 clusters); amplitude slopes +0.66 ± 0.30 (LSP), +0.56 ± 0.23 (non-LSP) |
| S4 carbon stars | **carbon stars do not drive the effect** | combined −0.411 ± 0.062 → −0.406 ± 0.062 (22 stars removed); GC: 0 C-rich stars with score ≥ 3 |
| S5 score classes | descriptive | field combined: score 3 −0.43 ± 0.08, score 4 −0.27 ± 0.11; APOGEE score 2 −0.72 ± 0.17, score 1 with period −0.40 ± 0.20. GC: score 3 −1.17 ± 0.25, score 2 −0.07 ± 0.37, score 4 (38 stars) unconstrained |
| S6 visit phase coverage | (a) **not single-phase sampling**; (b) **phase selection negligible** | median Δφ = 0.15 for LSP stars; Δφ > 0.5: β = −0.75 ± 0.33 (411 stars); mean visit dG_LSP = −0.0012 ± 0.0012 mag → bias 1e−4 dex |
| S7 Table 1 centring | descriptive | median-centred −0.54 (the v2 −0.53 is reproduced) comes from a −0.018 dex shift of the mean difference; mean-centred −0.37, common reference −0.33, none −0.38 |

Notes
- APOGEE, GALAH and DR19 samples already exclude [C/Fe] − [O/Fe] > 0.2; the paper did not say so (now stated).
- S2: the 183 stars without XP do not differ in Teff (3,720 vs 3,730 K), J−K, M_Ks, A_K, score, telescope, |b|, RUWE, visits or LSP
  fraction. Their LSP − non-LSP mean [Fe/H] difference is +0.14 dex vs −0.05 for the rest. Random 183-star subsets reach β ≥ +0.91 in
  0.8% of draws (exploratory). Cause unknown; reported in the paper.
- S2: the most influential stars are metal-poor ([Fe/H] median −1.7), warm (4,170 K), mostly non-LSP; removing them steepens β.
- S3: XP vs Harris slope (cluster means) 0.91 below and 0.57 above [Fe/H] = −1.5; median XP − Harris +0.15 and +0.10. The cluster
  incidence test uses Harris [Fe/H], so the XP behaviour only affects the within-cluster bias test.
- S6: the visit table oversamples LSP stars (776 of 1,054); the main multi-visit check in the paper uses the full sample.
- Exploratory: of APOGEE stars with XP [M/H] < −1, 1.5% have APOGEE [Fe/H] > −0.7 (Fig. 1 dip is not XP catastrophic outliers in the
  APOGEE overlap). XP − APOGEE vs J−Ks slope +0.014 ± 0.012 dex/mag (new Fig. 2b).
- Fig. 3: GSP-Spec bin ΔK = 0.9–1.5 gives β = +1.06 ± 0.36 (results in paper/figures/beta_profile.csv); now stated in the paper.

Checks done in other threads for this report
- Epoch GSP-Spec (audit/epoch_gspspec/, branch claude/project-thread-tg7ht1): DR4 `ap_rvs_epoch` covers only Cepheids and RR Lyrae
  (9,776 sources); 15 LPVs, none an LSP star; pre-registered gate failed → infeasible. TGE is a 2-D total-extinction map.
- 3-D dust maps and Magellanic depth/harmonic checks: pending in separate threads.
