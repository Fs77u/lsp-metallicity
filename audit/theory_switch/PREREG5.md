# Pre-registration 5 (cycle 2): why do metal-poor LSP giants show more mid-infrared excess?

Written 2026-12-19 ~04:40 UTC, after PREREG4 results were seen, **before any quantity below was computed** (only sample
counts were checked: stars with K−W3 and XP — GALAH 520 = 373 has_LSP + 147 non-LSP with A_puls > 0; DR19 829 = 601 + 228;
APOGEE 581 = 422 + 159). Frozen by commit on `claude/lsp-theory-prereg` (hash/time in `PREREG5_FREEZE.txt`).

## Known before this file (cycle 1)
H3: E = K−W3 on XP [M/H] (+ linear T_eff, M_Ks bins), has_LSP stars: −0.394 ± 0.032 mag/dex, all three surveys < −6σ.
Field metal-poor giants also pulsate more strongly (PREREG1 P2: −0.18 dex/dex; APOGEE −0.21). Pulsation drives mass loss
and dust, so the dust trend may simply follow the pulsation amplitude. H6: LSP RV amplitude also rises toward low [M/H].

## Set-up
Same samples, XP [M/H] metallicity, K−W3 from the 天文 library WISE table with the W3 cc_flag = '0' and w3sigmpro finite,
M_Ks bins, OLS with HC1 errors, inverse-variance combination of GALAH, DR19, APOGEE (code: `h4_test.py` loaders).
**Multiple testing (cumulative, as F asked): decision tests so far = 12, this file adds 4 → 16. Each test here at
alpha = 0.05/16 = 0.0031 two-sided, |z| >= 2.96.** "Discovery" additionally requires the same sign at p < 0.05 in at least
two surveys individually.

## Hypotheses and rules
**K1 Pulsation explains the dust trend.** E ~ bins + [M/H] + T_eff + log10 A_puls (has_LSP stars with A_puls > 0).
"Explained by pulsation" if the [M/H] coefficient's magnitude falls by >= 50% relative to the same fit without log A_puls on
the same stars AND is no longer significant (|z| < 2.96). "Not explained" if it stays significant and falls by < 25%.
Else "partly".
**K2 Specific to LSP stars.** All stars with E and A_puls > 0 or has_LSP: E ~ bins + [M/H] + T_eff + LSP + LSP×[M/H]
(LSP = has_LSP). "LSP-specific" if the interaction coefficient <= −2.96 sigma (steeper in LSP stars) AND the [M/H] slope in
non-LSP stars (main effect) has |z| < 2.96. "General to all LPVs" if the interaction |z| < 2.96 AND the main effect is
<= −2.96 sigma. Else "undetermined".
**K3 Dust tracks the LSP amplitude (dusty-cloud picture).** has_LSP stars: E ~ bins + [M/H] + T_eff + log10 A_LSP.
"Supported" if the log A_LSP coefficient >= +2.96 sigma; "opposite" if <= −2.96 sigma; else "not detected".
**K4 Not a temperature-scale artefact.** has_LSP stars: E ~ bins + [M/H] + (J−K_s)_0 instead of T_eff, with
(J−K)_0 = J−K − 1.5·A_K where A_K is the survey's extinction column (GALAH a_ks; DR19 0.36·E(B−V)·... not available
consistently → **use raw J−K_s for all three surveys**, 2MASS columns in each sample). "Robust" if the [M/H] coefficient is
<= −2.96 sigma; "not robust" otherwise.

## Not done
No other colours (W1, W4), cuts or metallicity scales; anything else is exploratory and labelled so.
