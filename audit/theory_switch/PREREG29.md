# Pre-registration 29 (cycle 25): is the APOGEE flip made by the APOGEE sample's ASPCAP quality cuts (selection bias)?

Written 2026-12-19 after cycles 22–24. The APOGEE sample (auditlib base_cuts) keeps only stars with ASPCAP T_eff 3200–4500 K,
log g < 2, S/N >= 70, no STAR_BAD flag and a finite, unflagged ASPCAP [Fe/H]. ASPCAP misreads large-amplitude stars (lsp-gc:
lower [M/H] for larger amplitude, 10.4σ). Selecting on whether ASPCAP "succeeds" selects on a quantity that depends on both
amplitude and true metallicity; such selection can create a spurious positive relation between amplitude and an independent
metallicity (ANN) among the kept stars. The DR19 sample has the same ASPCAP columns but was used WITHOUT these cuts.
**Hypothesis: applying APOGEE-style ASPCAP cuts to DR19 pushes the ANN slope of pulsation amplitude upward (toward the APOGEE
sign).** Written before any fit on cut subsets; frozen by commit (`PREREG29_FREEZE.txt`).

## Model (DR19 sample of y23_test.py; ANN [M/H] and T_ANN/1000 as in c27_test.py; M_Ks bins; OLS HC1)
Cut K (kept) = ASPCAP teff in [3200, 4500], logg < 2, snr >= 70, flag_bad == 0, fe_h finite, fe_h_flags == 0.
- **F1:** log A_puls ~ bins + ANN + T_ANN in K. "SELECTION FLIPS IT" if the ANN slope > 0 with p < 0.05; "NO FLIP" if < 0 with
  p < 0.05; else "unclear".
- **F2:** all DR19 stars, log A_puls ~ bins + ANN + T_ANN + kept + ANN×kept; the interaction (two-sided). "SELECTION SHIFTS THE
  SLOPE UP" if z >= +3.48 (the cumulative bar; 96 + 2 = 98 tests → |z| >= 3.48); the explanatory reading also reports p < 0.05.
Descriptive: sizes of K and not-K; the same fits for log A_LSP.

## Not done
No other cut combinations. If F1/F2 do not support it, the APOGEE pulsation flip stays unexplained.
