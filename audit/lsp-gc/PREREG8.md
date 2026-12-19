# Pre-registration, round 8 (written after round 7, before any round-8 computation)

Known: within-GC amplitude-dependent metallicity bias (measured [M/H] falls with log A_puls at fixed cluster, M_Ks, colour):
XP −0.19 ± 0.08, APOGEE −0.32 ± 0.17, GALAH −0.12 ± 0.35; meta −0.21 ± 0.07 (z = −3.0). Round 6 single-bias model refuted.
Round 7: cluster LSP test −0.95 (M_RP bins) vs −0.13 ± 0.34 (M_Ks bins).
Availability checked (counts only, no statistic): Gaia DR4 GSP-Spec (ap_rvs, RVS spectra, a measurement system not used so
far in this project) has mh_gspspec for 388 GC sample stars (score ≥ 1, A_puls > 0; 93 clusters, 65 with ≥ 2 stars);
DR4 GSP-Phot (ap_xp) for 445.

## H18, independent replication with Gaia DR4 GSP-Spec
Within-GC model as rounds 3–5 (cluster fixed effects + M_Ks + (BP−RP)_0 + log10 A_puls; cluster bootstrap 1,000;
GC members, not ellipsoidal, score_lpv ≥ 1, any M_RP, A_puls > 0).
- V25a: y = mh_gspspec (all finite values). REPLICATES if b < 0 at ≥ 2σ; CONTRADICTS if b > 0 at ≥ 2σ.
- V25b (quality): only stars whose flags_gspspec characters 1–13 are all '0' or '1'. Reported; same rule.
- V25c (time-resolved signature, new prediction): if the bias comes from the pulsation itself, the epoch-to-epoch scatter
  of GSP-Spec [M/H] grows with amplitude: log10 mh_gspspec_epoch_std ~ cluster FE + M_Ks + colour + log10 A_puls,
  coefficient > 0 at ≥ 2σ predicted (stars with ≥ 2 epochs). Refuted if ≤ 0.
- V25d (not independent of XP; descriptive): y = DR4 mh_gspphot.
- V25e meta: inverse-variance mean of XP (V20c), APOGEE (V18b), GALAH (V20b), GSP-Spec (V25a).
## Discovery rule
Hypothesis-level tests: 20 + 1 = 21 → Bonferroni |z| > 3.30 (two-sided). H18 is a discovery if V25e z ≤ −3.30 AND V25a
REPLICATES on its own (≥ 2σ, an independent spectrograph and pipeline that was not used to find the effect).
Otherwise "suggestive" (V25e ≤ −2) or "not supported".
