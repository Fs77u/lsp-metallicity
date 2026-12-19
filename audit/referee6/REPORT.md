# audit/referee6 — remaining items of the version-3 review (pre-registered U1–U8, commit 9a5512e)

All tests were written down in PREREGISTRATION.md and pushed before computing. Results in `results/`. Paper version 4.15.

| Test | Question | Result | Rule verdict |
|---|---|---|---|
| U1 | Survives independent temperatures? | (J−Ks)₀: APOGEE −0.38±0.12, GALAH −0.32±0.12, DR19 −0.49/−0.76; IVW −0.40±0.07 / −0.46±0.07. XGB T: IVW −0.31±0.09 / −0.39±0.09 | robust (all 4) |
| U1b | LSP−non-LSP T at fixed M_Ks, [Fe/H] | APOGEE 6±5 K (spec), 1±5 K (XGB); GALAH 20±9 / 13±8 K; DR19 2±5 / 3±4 K | no confounder signature |
| U1c / X1 | Cool-star reversal | XGB ≤3500 K: +0.31±0.48; cool in both: +0.55±0.53 (239). ASPCAP-cool stars have AK_TARG 0.42 vs 0.25 → J−Ks₀ bluer → overcorrected extinction | undecided |
| U2 | XP-less × top DFBETA | 5/27 overlap, expected 1.65, p=0.021; both removed −0.61±0.13 | stated |
| U3 | Bulge DR4 vs OGLE ×3 | Eq.10 on OGLE periods −1.05±0.13; OGLE rule on DR4 periods −0.30±0.14 → light curves, not definition. 1,624 DR4-only LSP (OGLE P1 median 50 d), cf. Mowlavi+2026 | explained |
| U3b | Fixed ΔK sign | bulge OGLE −1.20, DR4 −0.43; field −0.67 | same sign |
| U4 | Boundary concentration per survey | r<0.25: APOGEE −0.08, GALAH −0.24±0.12, DR19 −0.42/−0.70; IVW −0.26±0.07 | APOGEE-specific |
| U5 | XP corrections on wide sample | 18/18 negative (−0.11 to −0.50), primary −0.20±0.01 (178,562 stars; has_rv not reproducible) | sign robust |
| U6 | 2,541 vs 2,557 | Two independent cross-match tables; 0 DR3→DR4 id changes (v4.13 inference wrong) | explained |
| U7 | GC with all member giants | P(LSP-dom | giant) +0.32 (95% −0.19, +0.83); P(listed | giant) +0.66 (0.13, 1.23); conditional −1.05 reproduced | does not hold |
| U8 | Literature / DR4 period range | Corsaro2017, Ardern-Arentsen2025, Kushwahaa2026 verified & cited; 4 DOIs; 33–2,941 d confirmed | done |
| X2 (exploratory) | DR19 drop 40% vs 6% | Denominators differ (new sample pre-cut); like-for-like 10% vs 6%, explained by S/N (DR17 stars 540 vs 275) and [Fe/H]; DR17 term +0.02±0.13 | explained |

Deviations: U5 used 178,562 stars without the has_rv cut (kinematics table missing). U1 cubic J−K fit for DR19 (pre-registered sample) singular → not reported.
