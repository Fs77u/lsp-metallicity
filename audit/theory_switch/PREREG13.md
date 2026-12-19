# Pre-registration 13 (cycle 9): is the low-metallicity dust excess carried by carbon stars, by variability or by kinematics?

Written 2026-12-19 ~04:50 UTC, after cycle 8, **before any quantity below was computed**. Frozen by commit on
`claude/lsp-theory-prereg` (hash/time in `PREREG13_FREEZE.txt`).

## Why
Carbon stars form more easily at low metallicity and make a lot of dust, which could produce "metal-poor = dustier" without any
change in how oxygen-rich stars make dust. APOGEE's sample already excludes C-rich stars; GALAH and DR19 do not.

## Set-up
AllWISE colours as in PREREG12 (K−W4 primary, 22 µm; ph_qual A/B and cc_flags '0' in W4). XP [M/H]; M_Ks bins; T_eff;
extinction column; OLS HC1; combination over GALAH, DR19, APOGEE.
O-rich cut (fixed): GALAH: flag_c_fe == 0 and flag_o_fe == 0 and c_fe − o_fe <= 0.2; DR19: c_h and o_h finite and
(c_h − o_h) <= 0.2; APOGEE: already applied by base_cuts.
**Multiple testing: cumulative 52 + 3 = 55 → |z| >= 3.32.** Discovery: also p < 0.05, same sign, in at least two surveys.

## Tests and rules
- **C1 O-rich only:** K−W4 on [M/H] (+bins, T_eff, extinction). "O-RICH STARS SHOW IT" if <= −3.32 sigma; "carbon stars
  explain it" if |z| < 1; else inconclusive.
- **C2 At fixed variability (O-rich):** add log10 A_tot. "MORE DUST PER UNIT VARIABILITY AT LOW [M/H]" if the [M/H]
  coefficient <= −3.32 sigma.
- **C3 At fixed kinematics (O-rich, stars with Gaia DR3 kinematics as in PREREG9):** add V_pec. "METALLICITY AT FIXED
  KINEMATICS" if the [M/H] coefficient <= −3.32 sigma.
Descriptive: W3−W4 colour slope on [M/H] (O-rich).

## Not done
No other carbon cuts, bands or controls; anything else exploratory.
