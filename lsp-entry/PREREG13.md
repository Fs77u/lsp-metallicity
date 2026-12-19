# PREREG13 — round 12: a sharper catalogue-free LSP label from Gaia epoch photometry (time-scale split, no period search)

Written 2026-12-19 after PREREG12 (ASAS-SN labels: Se 0.50, Fp 0.23 → no power) and before any number below was computed.
Frozen by sha256 + time in PREREG13_FREEZE.txt. K becomes 30 (adds T1, T2); discovery level |z| > 3.16.
Data: Gaia DR4 epoch G in data/epoch (random subset of the PREREG1 universe; 2,485 stars now, more downloaded in the same random order;
the analysis uses whatever is present at the first run after 08:30 UTC, once).

## Label (no period search, so no aliasing)
Clean as PREREG2 (g_flux_over_error > 20, 2× 5σ clipping, >= 40 epochs, span >= 1000 d). Bin the light curve in 100-d bins (bins
with >= 3 epochs). A_long = sqrt(max(var(bin means) − mean(var within bin / n_bin), 0)); A_short = sqrt(max(median within-bin variance
− median epoch error², 0)). LSP-like = (A_long > k · A_short) AND (A_long > a_min). (k, a_min) chosen on a fixed random half of the
catalogued stars (seed 13) to maximise Se − Fp against the DR4 label, grid k ∈ {0.5, 0.75, 1, 1.5, 2, 3}, a_min ∈ {0.003, 0.005,
0.01, 0.02} mag; Se, Fp then measured on the other half.
## Gate: if held-out Se − Fp < 0.6, STOP: the tool is not good enough; report "no power" and do not compute T1.
## T1 (MAIN, only if the gate passes): logit P(LSP-like | giant) on [Fe/H] + M_Ks bins over all usable giants (catalogued or not).
Rule: z < −3.16 → "association seen without the Gaia catalogue (Gaia epoch, time-scale label)"; |z| < 1 → "not seen"; else gray.
Also report the PREREG12-style forward model with the held-out Se/Fp (beta_true 0 and −0.4) to state the test's power.
## T2: the same restricted to giants NOT in the DR4 catalogue. Prediction if entry bias created the effect: slope >= 0.
Rule: z > +2 → "entry-bias reading supported"; z < −2 → "association present outside the catalogue"; else "unclear".
Stated limit: same instrument as the catalogue (not external photometry), but independent of catalogue entry and of its classification.
