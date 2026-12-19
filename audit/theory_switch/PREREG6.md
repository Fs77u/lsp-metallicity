# Pre-registration 6 (cycle 3): is the "metal-poor LPVs look dustier" signal real dust or a photospheric colour effect?

Written 2026-12-19 ~04:45 UTC, after PREREG5 results were seen, **before any quantity below was computed** (only counts:
stars with K−W3 and XP — LSP-only (A_puls = 0) GALAH 92, DR19 170, APOGEE 106; with both components 281/431/316).
Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG6_FREEZE.txt`).

## Why
K−W3 at fixed T_eff falls with XP [M/H] in all LPVs (PREREG4 H3, PREREG5 K2). Real circumstellar dust is one reading. The
other is the photosphere: the 8 µm SiO band and water bands inside W3 are weaker in metal-poor M giants, which makes W3
brighter (K−W3 redder) WITHOUT any dust. The two readings make different predictions:
dust needs mass loss, which needs strong variability, so a dust trend should vanish in the least variable stars; a
photospheric trend should not care about amplitude.

## Set-up
Same samples, XP [M/H], E3 = K−W3 and E1 = K−W1 from the 天文 library WISE table (W3 cc_flag '0', w3sigmpro finite; W1
finite), M_Ks bins, T_eff linear, OLS HC1, inverse-variance combination of GALAH, DR19, APOGEE.
A_tot = max(A_LSP, A_puls) over fundamentals (G semi-amplitude). Tercile edges of log10 A_tot fixed from the pooled three
surveys' stars with E3.
**Multiple testing: cumulative 16 + 4 = 20 decision tests → each here at alpha = 0.05/20 = 0.0025, |z| >= 3.02.**
Discovery additionally needs the same sign at p < 0.05 in at least two surveys.

## Hypotheses and rules
**N1 Amplitude dependence of the trend.** All stars with E3: E3 ~ bins + [M/H] + T_eff + lA + [M/H]×lA, lA = log10 A_tot
(centred on the pooled median). "Dust-like" if the interaction coefficient <= −3.02 sigma (trend steeper in more variable
stars). Separately, the [M/H] slope in the lowest A_tot tercile (fit E3 ~ bins + [M/H] + T_eff there):
"photospheric part present" if <= −3.02 sigma. Both, one or neither can hold; all reported.
**N2 W1 control.** Same stars: slope of E1 = K−W1 on [M/H] (+bins, T_eff) and the difference slope(E3) − slope(E1)
(bootstrap error, 300 draws, fixed seed). "Excess beyond 3.4 µm" if the difference <= −3.02 sigma.
**N3 LSP-only stars.** Stars with A_puls = 0 (no pulsation component): E3 ~ bins + [M/H] + T_eff + log10 A_LSP.
"LSP amplitude carries dust" if the log A_LSP coefficient >= +3.02 sigma; "not detected" otherwise.
**N4 LSP vs pulsation amplitude.** Stars with both components: E3 ~ bins + [M/H] + T_eff + log10 A_LSP + log10 A_puls.
"LSP amplitude adds dust information beyond pulsation" if the log A_LSP coefficient >= +3.02 sigma. The difference of the two
coefficients is reported descriptively.

## Not done
No other bands, tercile edges, or metallicity scales; anything else exploratory.
