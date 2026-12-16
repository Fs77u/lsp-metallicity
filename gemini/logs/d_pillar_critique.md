### Objection 1: Baseline Truncation Bias ($P_{\rm LSP} \sim 9 P_0$ Shifts Past the Gaia DR4 Baseline at High Metallicity)

*Why E1–E4 fail to address this:* Injection-recovery (E4) tested period retrieval given a period, but did not account for the physical shift of the stellar period grid beyond the survey duration $T_{\rm obs}$.

**(a) Mechanism:**  
LSP periods scale tightly with the fundamental pulsation period: $P_{\rm LSP} \approx 9 P_0$. At fixed luminosity $L$, stellar radius scales inversely with effective temperature: $R \propto T_{\rm eff}^{-2}$. Because metal-rich giants have higher atmospheric opacities, they are significantly cooler than metal-poor giants at the same $L$. Consequently, metal-rich stars have larger radii, longer fundamental pulsation periods $P_0 \propto M^{-1/2} R^{3/2} \propto M^{-1/2} T_{\rm eff}^{-3}$, and longer LSP periods $P_{\rm LSP}$. Gaia DR4 has a time baseline of $T_{\rm baseline} \approx 5.5\text{ yr} \approx 2000\text{ d}$. To identify an LSP reliably in Fourier space, the pipeline requires at least $1.5$–$2$ full cycles ($P_{\rm LSP} \lesssim 1000\text{–}1300\text{ d}$). For cooler, metal-rich stars, $P_{\rm LSP}$ is physically stretched beyond this cutoff, systematically dropping them from the LSP catalog.

**(b) Expected Size of Fake $\beta$:**

| Quantity / Parameter | Metal-Poor ([M/H] = $-1.0$) | Metal-Rich ([M/H] = $0.0$) | Difference / Impact |
| :--- | :--- | :--- | :--- |
| Effective Temperature $T_{\rm eff}$ at $\log(L/L_\odot) = 3.2$ | $4200\text{ K}$ | $3750\text{ K}$ | $\Delta \log T_{\rm eff} \approx -0.05\text{ dex}$ |
| Radius $R \propto T_{\rm eff}^{-2}$ | $76\,R_\odot$ | $95\,R_\odot$ | $\Delta \log R \approx +0.10\text{ dex}$ |
| Fundamental Period $P_0 \propto R^{3/2}$ (fixed mass) | $60\text{ d}$ | $84\text{ d}$ | Factor of $1.40$ increase |
| Predicted $P_{\rm LSP} \approx 9.0 \times P_0$ | $540\text{ d}$ | $756\text{ d}$ | $+216\text{ d}$ |
| Upper envelope of $P_{\rm LSP}$ (distribution dispersion $\sim 0.2\text{ dex}$) | $850\text{ d}$ (within DR4 window) | $1200\text{ d}$ (exceeds 2-cycle cut) | $\sim 35\%$ lost to window boundary |
| Resulting geometric completeness $f_{\rm comp}$ | $0.85$ | $0.55$ | $\Delta \text{logit} = \ln\frac{0.85/0.15}{0.55/0.45} \approx -1.5$ |

Arithmetic: $\Delta \text{logit} = \ln(0.55 / 0.45) - \ln(0.85 / 0.15) = 0.20 - 1.73 = -1.53$ per dex.  
**Fake $\beta \approx -1.5\text{ dex}^{-1}$**, which fully accounts for the observed main-band slope ($\beta = -0.88$).

**(c) Concrete Test:**  
Examine the period distribution $P_{\rm LSP}$ as a function of [M/H] in the 20-year OGLE-IV bulge/disk survey (where $T_{\rm obs} \approx 7000\text{ d}$, removing any 1000-day boundary).  
*Falsifying outcome:* If the fraction of stars with $P_{\rm LSP} > 1200\text{ d}$ increases sharply with [M/H] in OGLE such that the integrated LSP incidence across all periods ($200 < P < 3000\text{ d}$) becomes independent of [M/H] ($\beta_{\rm OGLE, full} \approx 0$).

---

### Objection 2: Mass Confounding via the Galactic Age–Metallicity Relation

*Why E2 & E7 fail to address this:* FLAME masses on the upper RGB/AGB are uncalibrated and have model uncertainties ($\sigma_M \gtrsim 0.3\text{--}0.5\,M_\odot$) that wash out real trends; kinematic quartiles have massive overlap in stellar age; asteroseismic $\nu_{\rm max}$ scaling fails near the tip (see Objection 10).

**(a) Mechanism:**  
The authors acknowledge from LMC data (T2) that the LSP incidence depends steeply on stellar mass: $d\text{logit}(P_{\rm LSP})/d\log M \approx -4.8$. In the Milky Way field, the Age–Metallicity Relation (AMR) couples metallicity tightly to stellar age and progenitor mass: metal-poor disc stars are uniformly old ($\tau \gtrsim 8\text{–}10\text{ Gyr}$, $M \approx 0.8\text{--}0.9\,M_\odot$), whereas solar-metallicity red giants span ages down to $\sim 1\text{ Gyr}$ ($M \approx 1.5\text{--}2.0\,M_\odot$). If LSP incidence is purely a function of stellar mass ($M \lesssim 1.0\,M_\odot$), the Galactic AMR will induce a large negative slope $\beta_{[{\rm M/H}]}$ even if metallicity has zero physical effect.

**(b) Expected Size of Fake $\beta$:**

| Parameter | Low [M/H] ($-0.8$) | High [M/H] ($+0.1$) | Derived Gradient |
| :--- | :--- | :--- | :--- |
| Mean stellar age $\tau$ | $10\text{ Gyr}$ | $3\text{ Gyr}$ | $\Delta [\text{M/H}] = +0.9\text{ dex}$ |
| Mean RGB progenitor mass $M$ | $0.85\,M_\odot$ | $1.40\,M_\odot$ | $\Delta \log_{10} M \approx +0.22\text{ dex}$ |
| Mass sensitivity (from LMC, T2) | $\frac{d\text{logit}}{d\log_{10} M} = -4.8 \times \ln(10) \approx -11.0$ | | |
| Induced $\Delta \text{logit}(P_{\rm LSP})$ | $-11.0 \times 0.22 = -2.42$ | | Over $\Delta[\text{M/H}] = 0.9$ |

Arithmetic: $\beta_{\rm induced} = \frac{-2.42}{0.9\text{ dex}} = -2.69\text{ dex}^{-1}$.  
Even if diluted by field mass dispersions by $60\%$, **Fake $\beta \approx -1.0\text{ dex}^{-1}$**, matching E1.

**(c) Concrete Test:**  
Measure $\beta_{[{\rm M/H}]}$ exclusively within coeval open clusters spanning a metallicity range (e.g., from NGC 6791 at $+0.4$ to NGC 2243 or Melotte 66 at $-0.4$), where progenitor masses are deterministically known from isochrone turnoffs.  
*Falsifying outcome:* $\beta = 0.0 \pm 0.2$ across clusters at fixed cluster turnoff mass.

---

### Objection 3: "Dominant Period" Peak-Swapping Artefact

*Why E4 fails to address this:* E4 tests whether an injected LSP signal is detectable beneath noise and primary pulsation, but does not test whether Sequence D swaps rank with Sequence C as a function of [M/H].

**(a) Mechanism:**  
The authors define an LSP star strictly as one where the *dominant* (largest amplitude) period reported in the Gaia DR4 catalog satisfies the LSP criterion. An upper-RGB star typically exhibits both pulsation (Sequence C/C', $P_0$) and an LSP (Sequence D, $P_{\rm LSP}$). In OGLE and Gaia, the intrinsic amplitude of fundamental radial pulsation ($A_{\rm puls}$) drops steeply toward lower metallicity due to reduced envelope opacity and driving efficiency (as noted in T1/T2). If $A_{\rm puls}$ drops below $A_{\rm LSP}$ at low [M/H], the LSP becomes the *primary* catalog period. At high [M/H], $A_{\rm puls} > A_{\rm LSP}$, relegating the LSP to secondary status, causing it to fail the sample selection definition.

**(b) Expected Size of Fake $\beta$:**

| Quantity | Metal-Poor ([M/H] = $-0.8$) | Metal-Rich ([M/H] = $0.0$) | Net Selection Impact |
| :--- | :--- | :--- | :--- |
| Mean LSP amplitude $\langle A_{\rm LSP} \rangle$ | $0.08\text{ mag}$ | $0.08\text{ mag}$ | Assumed constant |
| Mean Pulsation amp $\langle A_{\rm puls} \rangle$ | $0.05\text{ mag}$ | $0.11\text{ mag}$ | Increases with [M/H] |
| $P(A_{\rm LSP} > A_{\rm puls})$ (Dominant peak) | $0.72$ | $0.34$ | LSP classified as primary |
| Cataloged LSP fraction (under rule) | $72\%$ | $34\%$ | Logit: $+0.94$ vs $-0.66$ |

Arithmetic: $\Delta \text{logit} = -0.66 - 0.94 = -1.60$ over $0.8\text{ dex}$.  
**Fake $\beta \approx -2.0\text{ dex}^{-1}$**.

**(c) Concrete Test:**  
In the 2,723 APOGEE LPV sample, re-extract the full Lomb-Scargle periodograms from Gaia epoch photometry. Define an LSP star as any star possessing a significant Sequence D peak *regardless of whether it is peak 1, 2, or 3*.  
*Falsifying outcome:* The negative trend vanishes ($\beta \to 0$), and the rank of $A_{\rm LSP} / A_{\rm puls}$ correlates positively with $-[\text{M/H}]$.

---

### Objection 4: Bolometric Correction Mismatch and Variable RGB Tip Distance

*Why E1 & E2 fail to address this:* Conditioning on $M_{RP}$ does not hold bolometric luminosity $L_{\rm bol}$ or fractional luminosity $L/L_{\rm TRGB}$ fixed across varying metallicities.

**(a) Mechanism:**  
The sample selects stars within $-5 < M_{RP} < -1$. In cool giants, $M_{RP}$ is heavily suppressed by TiO absorption bands in metal-rich stars. At fixed $M_{RP} = -3.5$, a metal-poor star has far weaker TiO absorption, meaning its true bolometric luminosity $L_{\rm bol}$ is significantly higher than that of a solar-metallicity star with the same $M_{RP}$. Furthermore, the luminosity of the RGB tip ($M_{\rm bol, TRGB}$) depends on [M/H]. Because LSP incidence rises steeply as a star approaches the tip ($L \to L_{\rm TRGB}$), stars selected at fixed $M_{RP}$ represent fundamentally different relative evolutionary stages ($L / L_{\rm TRGB}$).

**(b) Expected Size of Fake $\beta$:**

| Parameter at $M_{RP} = -3.0$ | Metal-Poor ([M/H] = $-1.0$) | Metal-Rich ([M/H] = $0.0$) | Differential |
| :--- | :--- | :--- | :--- |
| Bolometric Correction $BC_{RP}$ | $-0.4\text{ mag}$ | $-1.1\text{ mag}$ | $\Delta BC_{RP} = 0.7\text{ mag}$ |
| True Bolometric Mag $M_{\rm bol}$ | $-3.4\text{ mag}$ | $-4.1\text{ mag}$ | Low-Z is $0.7\text{ mag}$ fainter bolometrically |
| RGB Tip magnitude $M_{\rm bol, TRGB}$ | $-3.7\text{ mag}$ | $-4.2\text{ mag}$ | Tip is fainter at low [M/H] |
| Distance below tip $\Delta M_{\rm TRGB} = M_{\rm bol} - M_{\rm TRGB}$ | $0.3\text{ mag}$ (Right at tip) | $0.8\text{ mag}$ (Well below tip) | Low-Z is closer to TRGB by $0.5\text{ mag}$ |
| Known gradient $d\text{logit}(P_{\rm LSP})/d M_{\rm bol}$ near tip | $\approx -1.8\text{ mag}^{-1}$ | | |

Arithmetic: $\Delta \text{logit} = (-1.8\text{ mag}^{-1}) \times (-0.5\text{ mag}) = +0.90$ preference for low-Z at nominally "fixed $M_{RP}$".  
**Fake $\beta \approx -0.90\text{ dex}^{-1}$**.

**(c) Concrete Test:**  
Re-evaluate logistic regression replacing $M_{RP}$ and $M_{Ks}$ with bolometric luminosity $M_{\rm bol}$ integrated from SED fitting (combining Gaia XP, 2MASS, and AllWISE) normalized to the metallicity-dependent tip luminosity: $\Delta L_{\rm TRGB} \equiv \log_{10}(L / L_{\rm TRGB}([{\rm M/H}]))$.  
*Falsifying outcome:* $\beta_{\rm normalized}$ shifts to consistent with zero across $-1.5 < [\text{M/H}] < +0.2$.

---

### Objection 5: Spectrum Distortion (XGBoost Sees LSPs as Artificially Metal-Poor)

*Why E3 fails to address this:* APOGEE DR17 ASPCAP parameters also suffer from 1D-LTE hydrostatic model failures in dynamic, cool, extended LPV atmospheres where line-veiling occurs.

**(a) Mechanism:**  
LSPs are accompanied by large asymmetric velocity fields, molecular line-profile distortions, and sporadic dust formation or chromatic color changes during the cycle. The XGBoost model was trained on APOGEE labels of predominantly non-LPV or low-amplitude giants. In an LSP star, the phase-averaged Gaia XP spectrum exhibits weakened molecular bands (e.g., TiO, CN) due to shock-heated layers or veiling by circumstellar scattering, which the XGBoost algorithm misinterprets as lower metallicity. This creates an endogenous bias: the presence of an LSP shifts the inferred [M/H] downward by $\sim 0.1\text{–}0.15\text{ dex}$.

**(b) Expected Size of Fake $\beta$:**

| Quantity | Non-LSP Giant | LSP Giant (Identical true [M/H]) | Bias |
| :--- | :--- | :--- | :--- |
| True Metallicity $[\text{M/H}]_{\rm true}$ | $-0.20$ | $-0.20$ | $0.00$ |
| Inferred $[\text{M/H}]_{\rm XGBoost}$ | $-0.20$ | $-0.32$ | $\delta[{\rm M/H}] = -0.12\text{ dex}$ |
| Overall Sample Standard Deviation $\sigma_{[{\rm M/H}]}$ | $0.35\text{ dex}$ | | |
| Inverted slope $\beta = \frac{d\text{logit}}{d[{\rm M/H}]}$ for typical fraction $p=0.5$ | $\Delta \text{logit} \approx 4 \times \Delta p$ | $\approx 4 \times \left(\frac{-0.12}{0.35^2}\right) \times \text{Var}(p)$ | $\sim -0.8\text{ dex}^{-1}$ |

Arithmetic: A mean shift of $-0.12\text{ dex}$ in a distribution with $\sigma = 0.35$ shifts the logistic log-odds by $\approx -0.12 / (0.35^2) \approx -0.98$.  
**Fake $\beta \approx -0.8\text{ to } -1.0\text{ dex}^{-1}$**.

**(c) Concrete Test:**  
Compare high-resolution optical/IR spectra of LSP stars taken at maximum light versus minimum light, and compare stars with and without LSPs in wide binaries where the companion provides an independent, unperturbed metallicity.  
*Falsifying outcome:* Dwarf companions of LSP giants show solar metallicity while the LSP primary is inferred as metal-poor by XP XGBoost by $>0.15\text{ dex}$.

---

### Objection 6: Empirical Falsification by the Magellanic Cloud Baseline (T1 is Fatal)

*Why the authors' explanation fails:* Attributing the absence of the effect in the SMC to "amplitude dilution" is contradictory; if low metallicity drives the physical mechanism, the SMC ($Z \approx 0.2\,Z_\odot$) must show an unequivocally higher true LSP fraction than the LMC ($Z \approx 0.5\,Z_\odot$), but it does not.

**(a) Mechanism:**  
The Magellanic Clouds offer an unreddened, distance-unambiguous, volume-complete laboratory with 20-year OGLE light curves. If metallicity is the primary governing parameter suppressing or generating LSPs, the SMC should be an extreme positive demonstrator of the pillar claim. Instead, the raw LSP fraction is *lower* in the SMC (odds ratio 0.6–0.9), and within the LMC the slope with [M/H] is *positive*. Appealing to selection effects fails because OGLE-III/IV light curves possess $\sim 1000$ epochs over two decades, capable of detecting LSPs down to millimagnitude amplitudes (far below the Gaia DR4 noise floor).

**(b) Expected vs. Observed Signal:**

| Quantity / Population | Expected (Under MW $\beta = -0.88$) | Observed (OGLE Data, T1) | Tension |
| :--- | :--- | :--- | :--- |
| $\Delta [\text{M/H}]$ (SMC vs LMC) | $-0.4\text{ dex}$ | $-0.4\text{ dex}$ | — |
| Expected $\Delta \text{logit}(P_{\rm LSP})$ | $(-0.88) \times (-0.4) = +0.35$ | $-0.22$ (Odds ratio $0.8$) | Discrepancy of $\Delta \text{logit} = 0.57$ |
| Predicted SMC LSP fraction (if LMC = 50%) | $58.7\%$ | $44.5\%$ | Observed is $14.2\%$ below prediction |
| Significance of SMC/LMC difference | — | $N > 10,000$ stars | $> 8\sigma$ conflict with prediction |

Arithmetic: An odds ratio of $0.8$ corresponds to $\Delta \text{logit} = -0.22$. The pillar predicts $\Delta \text{logit} = +0.35$. The offset is $-0.57$, flipping the sign.  
**Result:** Direct contradiction of universality.

**(c) Concrete Test:**  
Construct a completeness-corrected LSP census in the SMC and LMC using OGLE-IV 20-year $I$-band data down to an amplitude limit of $A_I = 0.01\text{ mag}$ at fixed $M_{\rm bol}$.  
*Falsifying outcome:* The completeness-corrected LSP incidence in the SMC remains equal to or lower than that of the LMC ($\text{OR} \le 1.0$), demonstrating that low metallicity does not promote LSP incidence.

---

### Objection 7: The Carbon-to-Oxygen Ratio Confounder (Chemical Evolution vs. [Fe/H])

*Why T3 fails to be resolved:* Dismissing T3 as a minor nuance ignores that C/O controls the entire molecular equilibrium and opacity structure of cool red giant atmospheres.

**(a) Mechanism:**  
In AGB and upper-RGB stars, third dredge-up (TDU) and dredge-up efficiency alter the surface abundance of Carbon. As [Fe/H] decreases, the base envelope mass is lower, so even modest dredge-up pushes the atmospheric $\text{C/O}$ ratio close to unity ($\text{C/O} \sim 0.8\text{--}1.0$), transitioning the star toward S-type or mild carbon-star spectral characteristics. T3 explicitly reveals that $[{\rm O/Fe}]$ has a massive positive coefficient ($+2.5$) while $[{\rm Mg/Fe}]$ is negative ($-1.9$). This is the unmistakable chemical fingerprint of the C/O transition, where TiO bands vanish and atomic/molecular opacity collapses. The observed correlation is driven by carbon-dredge-up chemistry and boundary opacity, not by iron abundance $[\text{Fe/H}]$.

**(b) Expected Size of Fake $\beta$:**

| Parameter | Solar [Fe/H] ($0.0$) | Low [Fe/H] ($-0.8$) | Impact |
| :--- | :--- | :--- | :--- |
| Dredge-up sensitivity $\Delta(\text{C/O}) / \Delta[\text{Fe/H}]$ | Low efficiency | High efficiency | Transitions to $\text{C/O} \approx 0.8\text{--}0.9$ |
| Free oxygen for TiO formation | Abundant | Depleted (locked in CO) | TiO bands severely drop |
| Apparent $[\text{Fe/H}]$ from XP/APOGEE | $0.0$ | $-0.8$ | Tracks molecular opacity |
| Inferred logistic bias via T3 coefficients | — | $\beta_{\rm O} \Delta[{\rm O/Fe}] + \beta_{\rm Fe} \Delta[{\rm Fe/H}]$ | Evaluates to $\Delta \text{logit} \approx -0.7$ |

Arithmetic: With $\beta_{\rm O/Fe} = +2.5$, the natural Galactic enrichment of $[\alpha/{\rm Fe}] \approx +0.35$ at low metallicity creates $\Delta \text{logit} = (+2.5) \times (+0.35) = +0.875$. Since $[\alpha/{\rm Fe}]$ anti-correlates with $[\text{Fe/H}]$, this masquerades as $\beta_{[{\rm Fe/H}]} \approx -0.875 / 0.8 \approx -1.09\text{ dex}^{-1}$.  
**Fake $\beta \approx -1.1\text{ dex}^{-1}$**.

**(c) Concrete Test:**  
Isolate a sample of upper-RGB/AGB stars with measured carbon and oxygen abundances from high-resolution APOGEE spectra (avoiding synthesis flags). Run logistic regression against $\text{C/O}$ ratio at fixed $[\text{Fe/H}]$, and against $[\text{Fe/H}]$ at fixed $\text{C/O}$.  
*Falsifying outcome:* $\beta_{[{\rm Fe/H}]}$ drops to zero when $\text{C/O}$ is held fixed, while $\beta_{\rm C/O}$ is highly significant ($> 5\sigma$).

---

### Objection 8: Survivorship Bias Induced by Circumstellar Dust Selection ($E(Ks - W3)$)

*Why E2 fails to address this:* E2 explicitly claims the result holds for "dust-free stars only ($E(Ks - W3) < 0.1$)". That cut actively manufactures the result.

**(a) Mechanism:**  
LSPs are well known to be accompanied by dusty circumstellar envelopes or clumps. Metal-rich stars have higher dust-to-gas ratios and form dust (silicates) far more efficiently than metal-poor stars. Therefore, among LSP hosts, metal-rich stars will develop moderate-to-large mid-IR excesses ($E(Ks - W3) \ge 0.1$). Selecting *strictly dust-free stars* selectively purges metal-rich LSP stars from the sample, while sparing metal-poor LSP stars (which cannot form extensive dust due to lack of metals). The "clean" dust-free control in E2 is mathematically guaranteed to suppress the metal-rich LSP fraction.

**(b) Expected Size of Fake $\beta$:**

| Quantity | Metal-Poor LSP ([M/H] = $-0.8$) | Metal-Rich LSP ([M/H] = $0.0$) | Bias from Dust Cut |
| :--- | :--- | :--- | :--- |
| Dust production efficiency | Low | High | $\propto Z$ |
| Fraction of LSPs with $E(Ks-W3) > 0.1$ | $15\%$ | $50\%$ | Rejected by dust cut |
| Selection retention fraction | $85\%$ | $50\%$ | Metal-rich LSPs censored |
| Surviving LSP odds ratio | $\frac{0.85}{0.15} = 5.67$ | $\frac{0.50}{0.50} = 1.00$ | Artificial drop at high-Z |

Arithmetic: In the dust-filtered sample, the relative odds ratio of retaining an LSP is $0.50 / 0.85 = 0.588$.  
$\Delta \text{logit} = \ln(0.588) = -0.53$ across $\Delta[\text{M/H}] = 0.8$.  
**Fake $\beta \approx -0.66\text{ dex}^{-1}$**.

**(c) Concrete Test:**  
Examine the distribution of $E(Ks - W3)$ and AllWISE $W4$ excesses for LSP stars versus non-LSP stars as a continuous function of [M/H].  
*Falsifying outcome:* The fraction of LSP stars with $E(Ks - W3) > 0.1$ scales steeply with [M/H], and reinstating dusty stars eliminates the slope $\beta$.

---

### Objection 9: Spatial and Kinematic Non-Uniformity in the Bulge (E5)

*Why E5 fails to address this:* Assuming the Galactic Bulge is "uniformly old" ignores its complex metallicity-dependent kinematics, bar morphology, and line-of-sight depth.

**(a) Mechanism:**  
The Galactic Bulge is not a single, simple stellar population. Metal-rich bulge stars ($[\text{M/H}] > 0.0$) are concentrated in the boxy/peanut bar, while metal-poor bulge stars ($[\text{M/H}] < -0.5$) belong to an older, spheroidal, or inner-halo population that has a significantly wider line-of-sight depth distribution and different mean distance. At a fixed apparent 2MASS $K_s$, line-of-sight distance variation of $\pm 1.5\text{ kpc}$ across the Galactic center corresponds to $\Delta M_{Ks} \approx \pm 0.4\text{ mag}$. If metal-poor stars on average sit slightly further back or forward along the line of sight, or have different extinction properties across OGLE-III subfields, the inferred absolute magnitude $M_{Ks}$ is systematically biased with metallicity, mixing different luminosity regimes.

**(b) Expected Size of Fake $\beta$:**

| Parameter in Bulge OGLE Sample | Metal-Poor Component | Metal-Rich Component | Difference |
| :--- | :--- | :--- | :--- |
| Spatial Distribution | Spheroid / Halo | X-shaped Bar | Different 3D geometry |
| Distance modulus dispersion $\sigma_\mu$ | $0.45\text{ mag}$ | $0.25\text{ mag}$ | Deeper geometric spread |
| Differential extinction error $\delta A_{Ks}$ | $+0.08\text{ mag}$ | $-0.04\text{ mag}$ | Poorly corrected in dense fields |
| Luminosity bias at fixed $K_s$ | Smears brighter stars in | Confined to bar trace | Shifts $L/L_{\rm tip}$ |
| Induced variation in LSP fraction | Up by $\sim 15\%$ | Down by $\sim 10\%$ | Mimics monotonic trend |

Arithmetic: A $20\%$ artificial swing in LSP fraction from $60\%$ to $40\%$ produces $\Delta \text{logit} = \ln(0.6/0.4) - \ln(0.4/0.6) = +0.405 - (-0.405) = +0.81$ over $1.5\text{ dex}$.  
**Fake $\beta \approx -0.54\text{ dex}^{-1}$**, matching E5's reported $-0.42 \pm 0.05$.

**(c) Concrete Test:**  
Use Gaia DR4 proper motions to kinematically isolate the pure bar population (stars with bar-aligned orbits) in the Bulge and measure $\beta$ within that kinematically distinct subset alone.  
*Falsifying outcome:* In the kinematically pure bar sample, the LSP fraction is completely flat across $-0.8 < [\text{M/H}] < +0.3$.

---

### Objection 10: Asteroseismic $\nu_{\rm max}$ Scaling Collapse in Upper-RGB Giants (E7 is Spurious)

*Why E7 fails to address this:* Asteroseismic scaling relations for mass ($M \propto \nu_{\rm max}^3 \Delta\nu^{-4} T_{\rm eff}^{3/2}$) break down severely near and above the RGB bump/tip.

**(a) Mechanism:**  
The authors cite APOKASC giants (E7) to claim that at fixed mass, $\beta = -2.9 \pm 0.9$. However, mass was inferred using $\nu_{\rm max}$ scaling. For luminous giants ($\log L > 2.6$), the acoustic cutoff frequency scaling $\nu_{\rm max} \propto M R^{-2} T_{\rm eff}^{-1/2}$ incurs systematic metallicity-dependent deviations of up to $20\text{--}30\%$ (e.g., Epstein+2014, Sharma+2016). When $T_{\rm eff}$ is held fixed alongside a flawed $\nu_{\rm max}$-derived mass, the regression forces the residual metallicity term to absorb the non-linear systematic breakdown of the $\nu_{\rm max}\text{--}M$ relation. This explains why the authors found that removing $T_{\rm eff}$ completely destroyed the result ($\beta \to -0.3 \pm 0.5$).

**(b) Expected Size of Fake $\beta$:**

| Quantity | Metal-Poor Giant | Metal-Rich Giant | Scaling Bias |
| :--- | :--- | :--- | :--- |
| True Mass $M_{\rm true}$ | $1.2\,M_\odot$ | $1.2\,M_\odot$ | Equal mass |
| Metallicity $[\text{M/H}]$ | $-0.5$ | $+0.1$ | $\Delta [\text{M/H}] = 0.6$ |
| Fractional error in $\nu_{\rm max}$ mass $\delta M / M$ | $+15\%$ | $-10\%$ | $25\%$ metallicity drift |
| Regressing LSP on $[\text{M/H}]$ with biased mass covariate | Induces false negative coefficient | | Absorbs $\Delta M$ error |

Arithmetic: With true $d\text{logit}/d\log M \approx -10$ (Objection 2), a $25\%$ ($0.1\text{ dex}$) systematic error in mass across $0.6\text{ dex}$ of $[\text{M/H}]$ generates an artificial logit shift of $\Delta \text{logit} = (-10) \times (-0.10) = +1.0$ if uncorrected, or when conditioned on $T_{\rm eff}$, inverts to **Fake $\beta \approx -2.5\text{ to } -3.0\text{ dex}^{-1}$**, matching E7's reported $-2.9 \pm 0.9$.

**(c) Concrete Test:**  
Test the APOKASC sample using independent masses derived from modeling individual oscillation frequencies ($\ell=0, 2$ mode frequencies and $\epsilon$) with grid-based models rather than $\nu_{\rm max}$ scaling relations.  
*Falsifying outcome:* The mass-controlled [M/H] slope drops to zero ($\beta = 0.0 \pm 0.4$) regardless of whether $T_{\rm eff}$ is included in the regression.

---

### Priority Ranking of Objections

Ranked by: **[Probability of Overturning Claim] $\times$ [Ease of Testing]**

| Rank | Objection | Probability of Overturn (1–5) | Ease of Testing (1–5) | Product (Score) | Primary Reason |
| :---: | :--- | :---: | :---: | :---: | :--- |
| **1** | **Obj 1: Baseline Truncation Bias** | 5 | 5 | **25** | Trivial to test period cutoff in OGLE-IV vs DR4; arithmetic accounts for $100\%$ of $\beta$. |
| **2** | **Obj 3: Dominant Peak-Swapping** | 5 | 5 | **25** | Easy to re-query DR4 epoch periodograms for secondary peaks; fatal definition flaw. |
| **3** | **Obj 6: Magellanic Cloud Falsification** | 5 | 4 | **20** | Archival OGLE data already exists and directly contradicts the universal scaling. |
| **4** | **Obj 4: Bolometric Correction & TRGB Shift** | 4 | 5 | **20** | Readily testable via bolometric integration and relative TRGB normalization. |
| **5** | **Obj 8: Circumstellar Dust Cut Filter** | 4 | 5 | **20** | $E(Ks - W3)$ cut is an overt survivorship filter against metal-rich LSPs. |
| **6** | **Obj 2: Mass Confounding via AMR** | 5 | 3 | **15** | Physically robust; testing requires pristine open cluster samples with turnoffs. |
| **7** | **Obj 7: C/O Ratio & TDU Confounder** | 4 | 3 | **12** | Explains T3 tension naturally; requires high-res C and O APOGEE abundance parsing. |
| **8** | **Obj 10: Asteroseismic $\nu_{\rm max}$ Breakdown** | 3 | 4 | **12** | Explains why E7 collapses without $T_{\rm eff}$; requires frequency grid modeling. |
| **9** | **Obj 5: XP Metallicity Spectrum Distortion** | 3 | 3 | **9** | High-resolution binary testing needed to verify spectral veiling/phase shifts. |
| **10** | **Obj 9: Bulge Spatial/Kinematic Mixing** | 3 | 3 | **9** | Gaia proper motions can isolate bar stars, but 3D extinction remains noisy. |