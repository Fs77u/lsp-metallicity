# Pre-registration EP2: noise and robustness checks of the EP classification (requested by the final external review)

Written 2026-12-19 ~09:20 UTC, after the EP results (d9fb6ca) were known, before any BP/RP epoch was downloaded and before any
of the variants below or any red-noise simulation was computed. Code: ep6_*.py.

## Data added
For every star with own y=1 (3,470) and for all 1,399 non-ELL catalogue members (calibration), the G/BP/RP epoch photometry is
re-fetched (same datalink service; RP and BP fluxes). Nothing else changes.

## Cuts (each alone and all together = "clean")
1. **Two-band confirmation:** a y=1 star keeps y=1 only if a sinusoid at its own dominant G frequency fitted to the RP epochs has
   semi-amplitude > 3 sigma (least-squares error scaled by sqrt(reduced chi2)) and A_RP/A_G between 0.3 and 1.5; otherwise y=0.
2. **Aliases:** dominant frequency within 2e-4 d^-1 of 1/365.25 d^-1 or of 2/365.25 d^-1 -> y=0 (also reported with these stars dropped).
3. **P_dom < 1,500 d:** dominant period ≥ 1,500 d -> y=0 (also reported with these stars dropped).
4. **RUWE < 1.4** (GALAH table value; stars with RUWE ≥ 1.4 dropped).
5. **T_eff > 3,500 K** (GALAH; cooler stars dropped).
For each variant: β over all giants (E1 model: 0.25-mag M_Ks bins merged to ≥30 stars, [Fe/H], G, log N_epochs) and among non-members.

## Luminosity bands
ΔK = M_Ks − (−6.92 − 0.62[Fe/H]) (paper's TRGB relation). β for |ΔK| < 0.5 and for ΔK > +0.9, all giants and non-members, main labels and "clean" labels.

## Red-noise false-positive calibration on non-members
For every non-member (5,469) and 3 timescales τ = 100, 300, 1,000 d: simulate an Ornstein–Uhlenbeck (damped random walk) light
curve at the star's own epochs with total standard deviation equal to the star's observed G-magnitude standard deviation
minus nothing (conservative: all observed variance treated as red noise; white noise with the quoted errors added on top), run the
identical classifier (ep2), and record y_sim. Report per τ: FPR = mean y_sim; and β_sim, the [Fe/H] slope of y_sim with the E1 model
(true slope is zero by construction, so β_sim measures how much of the observed slope red noise with each star's own variance,
cadence and brightness could create).

## Decision rules (fixed now)
- **R1 (clean):** β_clean over all giants < 0 with z ≤ −2 → "survives the noise cuts"; 95% interval entirely above −0.30 → "removed by the noise cuts"; else grey.
- **R2 (red noise):** if for any τ β_sim ≤ −0.15, or FPR_sim ≥ 0.5 × the observed non-member LSP-dominated fraction (0.346), the
  non-member result is declared "not interpretable as LSP occurrence"; otherwise "red noise does not explain the non-member slope".
- Final EP statement in the paper = R1 and R2 together.
