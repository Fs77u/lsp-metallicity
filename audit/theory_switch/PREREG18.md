# Pre-registration 18 (cycle 14): a second spectrum-free instrument — the radial metallicity gradient of the disc

Written 2026-12-19 ~05:10 UTC, after cycle 13, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG18_FREEZE.txt`).

## Why
Kinematics (cycle 10) gave a real but smaller-than-predicted dust gradient (IV/O = 0.63). The disc's radial metallicity
gradient (outer disc more metal-poor) is a second population proxy that needs no spectrum: Galactocentric radius R_gal from
position and parallax. If metallicity really sets dust and LSP amplitude, stars farther out should be dustier and have larger
LSP amplitudes; a readout artefact gives nothing.

## Set-up
O-rich samples (dust) and all has_LSP stars (LSP amplitude) as before, XP [M/H]. R_gal and Z from astropy's default
Galactocentric frame using ra, dec and the parallax already used for M_Ks. Controls in every model: M_Ks bins, log10 d,
|Z| and |sin b| (crowding, height), plus T_eff and extinction for K−W4. OLS HC1, three-survey combination.
First stage F = slope of XP [M/H] on R_gal (must be <= −bar, else "test not possible"); reduced form R = outcome on R_gal.
**Multiple testing: cumulative 66 + 2 = 68 → |z| >= 3.38.** Discovery: also p < 0.05, same sign, in >= 2 surveys.

## Tests and rules
- **G1 K−W4 (O-rich):** "REAL RADIAL GRADIENT" if R >= +3.38 sigma; "not seen" if |R| < 1 sigma while |O·F|/se(R) >= 3;
  else inconclusive. IV = R/F vs O reported.
- **G2 log10 A_LSP (has_LSP):** same rule.

## Not done
No other radius definitions or controls; anything else exploratory.
