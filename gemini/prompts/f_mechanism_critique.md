{{include:prompts/pillar_brief.md}}

# Round 2: we tested mechanism hypotheses. Act as a hard-nosed referee and theorist.

Pre-registered results (docs/stage5_mechanism_prereg.md):
- P11 "convective vigour": Gaia astrometric_excess_noise converted to AU (photocentre jitter from giant convection cells), 9,791 O-rich LPVs, -3.8<M_RP<-2, d<4 kpc. At fixed M_RP, G, distance: d log10(jitter_AU)/d[M/H] = -0.048 +/- 0.029 (1.6 sigma, registered pass needed 3 sigma). Adding jitter to the LSP logistic changes beta[M/H] from -1.223 to -1.215 (0.7%). -> FAIL.
- P14 (your H2, Fe-bump damping): our linear non-adiabatic l=1 solver with the inner boundary moved from logT=4.5 to 5.6 (Fe bump included), self-consistent MLT envelopes, M=1.0/1.5, logL 3.0-3.6, Z=0.002/0.006/0.014, frozen-convection prescription delta F_conv=0: the outer oscillatory-convective mode's growth rate and frequency are unchanged to 3 decimals (mode energy is 99% above logT=4). dlog eta/dlogZ = +0.03 (wrong sign). -> FAIL.
- P12 (minimum-luminosity threshold of Saio modes shifting with Z): no mode satisfies Saio's observability criterion omega_r <= |omega_i| anywhere in the grid in either prescription; omega_r/eta is flat with Z (2.38 vs 2.35). -> undecidable, no support. At fixed L our Z=0.002 envelopes are ~550 K hotter than Z=0.014.
- P15 (size/temperature type): APOGEE 2,723 stars, logit LSP ~ [Fe/H] + cubic(M_Ks) + log10 Teff: Teff coefficient +3.3 +/- 2.7 (1.2 sigma), [Fe/H] -0.36 -> -0.23 (37% shrink). Grey. Exploratory: within [Fe/H]<-0.45 hotter stars have more LSP (+9.6 +/- 2.7 per dex Teff), within [Fe/H]>-0.2 the opposite (-15 +/- 8).
- Evolutionary mixture (Lu+2026 missing metal-rich luminous RGB) cannot work: that deficit is at [Fe/H] > 0 while our effect lives at -1.1 < [M/H] < -0.3.

Your earlier H1 (tachocline dynamo), H3 (density inversion), H4 (H-shell breathing), H5 (giant-cell coherence), H6, H7 remain untested.

Tasks:
1. Point out any flaw in how we tested P11, P14, P12, P15 that would let a killed idea survive (be specific: which assumption, and what test would fix it).
2. Re-rank ALL remaining hypotheses (yours plus any new one you now think is better) given these results. For the top two, give a concrete, cheap test with the data listed in the brief, the expected sign and size, and the kill condition. Use tables for numbers; recompute any number you quote.
3. The data say "metal-poor: LSP more often but smaller (at fixed mass)" and "lighter: LSP more often and larger". Name the simplest single control variable (a combination of L, M, Z, Teff) that could produce both, and say how to test it.
Keep it under 1,500 words.
