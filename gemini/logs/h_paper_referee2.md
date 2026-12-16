**Referee Report on manuscript: "Metal-poor Galactic red giants are more likely to show long secondary periods" (F. [surname to be completed])**

### Overall Evaluation and Recommendation

**Recommendation:** **Reject** (unless subject to a complete, rigorous overhaul equivalent to a new submission).  
**Probability of acceptance in current form:** $< 5\%$.

While the question addressed—the metallicity dependence of long secondary periods (LSPs)—is important and the compilation of *Gaia* DR4, APOGEE DR17, and OGLE data represents substantial effort, the paper suffers from critical procedural, statistical, and interpretational flaws. The headline observational detection ($3.1\sigma$) is fragile to known spectroscopic systematics, the logistic regression neglects errors-in-variables and selection conditioning, and the text includes unreproducible theoretical modeling generated in consultation with large language models.

---

### Three Most Important Changes Required
1. **Resolve the desk-reject editorial issues and remove the unreproducible mechanism section:** The manuscript must have a proper authorship/affiliation block, and the unverified non-adiabatic pulsation / thermostat calculations (Section 6.3) must either be documented with full reproducibility (equations, boundary conditions, opacities, and archived code) or stripped down entirely.
2. **Account for measurement error and systematic zero-point shifts in the logistic regression:** Re-evaluate the APOGEE and XP logistic regressions using an errors-in-variables / Bayesian hierarchical framework that accounts for parallax uncertainties and metallicity errors. Demonstrate whether the headline slope survives when a potential 0.04 dex spectroscopic bias between LPV phases/types is introduced.
3. **Tone down headline claims across the Abstract and Conclusions:** The conclusion that metallicity "regulates" LSP occurrence is contradicted by the SMC null result, the strong degeneracy with [C/O] ($r = 0.70$), and the loss of significance upon controlling for $T_\mathrm{eff}$ ($\beta = -0.22 \pm 0.16$, $1.4\sigma$). Claims must be strictly bounded as an empirical correlation in specific Galactic samples.

---

### Itemised Comments

#### Category (A): Reject-Unless-Fixed

**A.1. Incomplete submission metadata and editorial desk-reject triggers**
* *Quote:* `\author{F. [surname to be completed]\inst{1}}`, `\institute{[Affiliation to be completed]}`, and `[AI-use statement to be completed: ... Google Gemini for critical review and for generating candidate mechanisms in six rounds ...]`.
* *Critique:* A manuscript with placeholder author names, missing affiliations, and an uncompleted AI statement stating that an LLM generated the candidate physical mechanisms is unpublishable and would be summarily desk-rejected by an A&A editor. Astronomy & Astrophysics policy requires full author identification, verifiable institutional affiliation, and strict scholarly accountability for all theoretical claims.
* *Fix:* Insert full author names, verified affiliations, and provide an explicit declaration of human verification of all analysis steps. Remove LLM prompt logs from the scientific rationale.

**A.2. Fragility of the headline APOGEE result to spectroscopic zero-point shifts**
* *Quote:* Section 4.2: *"The size of the effect is modest. At fixed luminosity, LSP stars are on average 0.04 dex more metal-poor than non-LSP stars in APOGEE. We take $\beta = -0.36 \pm 0.12$ as our headline value..."* and Section 5: *"We cannot exclude a similar bias of 0.04 dex in APOGEE itself."*
* *Critique:* The entire statistical signal corresponds to an average difference of only $\Delta\feh = 0.04\text{ dex}$. In Section 5, you demonstrate that an identical 0.03 dex bias in XP metallicity reduces the slope by 73% (from $-0.89$ to $-0.24$). If ASPCAP spectra of LPVs with large velocity variations or molecular veilings suffer a systematic offset of merely $0.03\text{--}0.04\text{ dex}$ between stars with and without dominant LSPs, the APOGEE signal drops below statistical significance.

| Model / Shift Scenario | $\Delta\feh$ (LSP vs non-LSP) | Inferred $\beta$ | Nominal Significance |
| :--- | :---: | :---: | :---: |
| Reported APOGEE headline | $-0.040\text{ dex}$ | $-0.36 \pm 0.12$ | $3.0\sigma$ |
| With $T_\mathrm{eff}$ control (Sec. 4.2) | — | $-0.22 \pm 0.16$ | $1.4\sigma$ (Null retained) |
| Synthetic shift: $+0.02\text{ dex}$ bias | $-0.020\text{ dex}$ | $\approx -0.18 \pm 0.12$ | $1.5\sigma$ (Null retained) |
| Synthetic shift: $+0.04\text{ dex}$ bias | $0.000\text{ dex}$ | $\approx 0.00 \pm 0.12$ | $0.0\sigma$ |

* *Fix:* You must perform a formal sensitivity/marginalisation test: inject a prior on the ASPCAP LPV systematic bias $\delta_{\rm sys} \sim \mathcal{N}(0, 0.03^2)$ into the likelihood and report the posterior distribution of $\beta$. Unless $\beta$ remains bounded away from zero under realistic ASPCAP systematic uncertainties, the headline claim must be downgraded to marginal or tentative.

**A.3. Unreproducible theoretical modeling in Section 6.3**
* *Quote:* Section 6.3: *"We computed linear non-adiabatic dipole modes of convective envelopes in the spirit of Saio et al. (2015)... A metal-cooled thermostat... The radiative cooling time of the optically thin upper atmosphere, computed from MARCS models..."*
* *Critique:* An observational paper cannot present private, undocumented numerical non-adiabatic pulsation calculations and MARCS radiative relaxation estimates in three narrative paragraphs without providing the code, numerical boundary conditions, treatment of turbulent pressure, mixing length $\alpha_{\rm MLT}$, or opacity tables. This violates A&A reproducibility requirements.
* *Fix:* Completely remove Section 6.3 (and the accompanying LLM mechanism generation narrative) or transfer the full numerical code, boundary conditions, model grid parameters, and pulsation equations to a public repository with an accompanying detailed technical appendix.

---

#### Category (B): Major Revisions

**B.1. Neglect of errors-in-variables and parallax uncertainty propagation**
* *Quote:* Section 3.1: *"We model the probability that a star is an LSP star as $\mathrm{logit}\,P(\mathrm{LSP}) = \alpha_{j} + \beta\,[\mathrm{M/H}] + \boldsymbol{\gamma}\cdot\mathbf{x}$, where $\alpha_j$ is a free intercept for each luminosity bin $j$ (0.25--0.3 mag bins in $M_{G_\mathrm{RP}}$ or $\Delta K$)..."*
* *Critique:* Standard logistic regression assumes exact, error-free covariates. Both the predictor ($[\mathrm{M/H}]$) and the binning parameter ($M_{K_s}$ or $\Delta K$, derived from $\varpi$) have substantial measurement uncertainties.
  1. Measurement errors in $[\mathrm{M/H}]$ ($\sigma_{[\mathrm{M/H}]} \sim 0.10\text{--}0.15\text{ dex}$) cause classic regression attenuation (bias towards zero), which distorts the true slope.
  2. Parallax uncertainties at $\varpi/\sigma_\varpi \sim 5$ cause asymmetric distance errors and Lutz–Kelker/Eddington bias, scattering stars across the sharp 0.25–0.3 mag $\Delta K$ bins. Because the true LSP fraction varies non-linearly with luminosity, bin migration induces artificial trends with any property correlated with distance or magnitude.
* *Fix:* Implement an errors-in-variables logistic regression (e.g., using a Bayesian framework with `Stan` or `pymc`, or SIMEX) that integrates over the posterior probability distribution of each star's absolute magnitude (via $P(r|\varpi, \sigma_\varpi)$ with an appropriate Galactic spatial prior) and metallicity measurement error.

**B.2. Forking paths, post-hoc subsetting, and multiple comparisons in Fig. 4**
* *Quote:* Section 3.3: *"The APOGEE test, the population test, and the globular-cluster and wide-binary tests... were specified... in documents committed to a public repository... We report all outcomes..."*
* *Critique:* While pre-registration of initial test criteria is commendable, Section 4 and Figure 4 present dozens of subsequent ad-hoc cuts: amplitude cuts ($<0.05$, $<0.03$), APOGEE visit cuts ($\ge 3$), Mira removal on the AGB, varying $\Delta K$ bin ranges, RUWE and core distance cuts in GCs, and alternative weight caps (3.3 vs 10). The wide spread of $\beta$ across these choices (spanning $-0.13$ to $-1.8$) reveals significant researcher degrees of freedom that post-date pre-registration.
* *Fix:* Clearly partition Section 4 into "Pre-registered Confirmatory Tests" and "Post-hoc Exploratory Analyses". Report family-wise error rate or false discovery rate (FDR) corrections across the grid of exploratory kinematic and luminosity slices shown in Figure 4.

**B.3. Disqualification of [Fe/H] by $T_\mathrm{eff}$ and [C/O] conditioning**
* *Quote:* Section 4.2: *"Adding the ASPCAP effective temperature reduces the slope to $-0.22 \pm 0.16$. Because metal-poor giants are hotter at fixed luminosity, this last model partly removes the effect it is meant to measure, and we do not adopt it."* and Section 5: *"Adding APOGEE [C/O] to the regression reduces the [Fe/H] coefficient to $-0.08 \pm 0.17$..."*
* *Critique:* Dismissing the $T_\mathrm{eff}$ model because it "removes the effect" is scientifically circular. In giant envelopes, stellar radius and effective temperature are fundamental physical boundary conditions, whereas metallicity is an indirect driver. The fact that $\beta_{[\mathrm{Fe/H}]}$ becomes consistent with zero ($p = 0.17$) once $T_\mathrm{eff}$ is held constant indicates that the data cannot distinguish between a direct chemical effect and a structural $T_\mathrm{eff}/R$ effect. Coupled with the collapse of $\beta_{[\mathrm{Fe/H}]}$ to $-0.08 \pm 0.17$ upon introducing [C/O], the headline claim that *iron abundance* controls the phenomenon is unproven.
* *Fix:* Explicitly state in the Abstract and Results that the correlation with [Fe/H] is entirely degenerate with [C/O] and is statistically indistinguishable from a dependence on effective temperature at fixed luminosity.

---

#### Category (C): Minor Inconsistencies and Textual Corrections

**C.1. Unjustified headline causal wording in Abstract and Conclusions**
* *Quote (Abstract):* `"Metallicity, or a quantity tightly linked to it, regulates how often LSPs appear."`
* *Quote (Conclusion 1):* `"At fixed luminosity, metal-poor Galactic red giants are more likely to show a long secondary period."`
* *Quote (Conclusion 4):* `"...so it is not a consequence of age or population."`
* *Critique:* The verb "regulates" implies an established physical mechanism that the paper does not demonstrate, and "not a consequence of age or population" ignores the total lack of direct mass measurements for the field stars.
* *Fix:* Weaken the language to reflect an observational association in Galactic field stars.
  * *Revise Abstract to:* *"In the Milky Way, the detected incidence of LSPs shows an empirical anti-correlation with spectroscopic metallicity proxies at fixed luminosity, though the trend cannot be cleanly separated from [C/O], is degenerate with effective temperature, and is not observed in the Magellanic Clouds."*
  * *Revise Conclusion 4 to:* *"...suggesting that Galactic kinematic population membership alone does not explain the correlation, although unconstrained initial mass and age variations within populations remain a potential confounding factor."*

**C.2. Incomplete handling of selection function in the Horvitz–Thompson weighting**
* *Quote:* Section 3.2: *"Corrected values of $\beta$ weight each detected LSP by the inverse of its recovery probability (Horvitz--Thompson), with the weights capped at 3.3 or 10."*
* *Critique:* Truncating Horvitz–Thompson weights at arbitrary thresholds (3.3 or 10) produces a biased estimator of unknown expectation. Furthermore, Horvitz–Thompson weighting applied to a logistic regression likelihood without adjusting the non-detections (zeros) violates the underlying Bernoulli trial formulation.
* *Fix:* If using inverse-probability weighting in binary regression, use standard survey-weighted generalized linear modeling (e.g., pseudo-likelihood methods), and evaluate sensitivity to the capping threshold systematically via an explicit bootstrap curve.

**C.3. Apparent discrepancy in Globular Cluster score filtering**
* *Quote:* Section 4.6: *"Second, the sign depends on the quality of the LPV candidates: including the lowest-score candidates ($\mathrm{score\_lpv} = 1$, 75% of cluster members, with an LSP fraction of only 3%) reverses it ($+0.26 \pm 0.18$)."*
* *Critique:* If 75% of cluster members have $\mathrm{score\_lpv} = 1$, the sample of 394 stars is drawn from a tiny 25% tail of high-scoring variables in dense cluster environments. You must verify whether `score_lpv` itself has a metallicity dependence in *Gaia* DR4 (e.g., due to background contrast or higher core crowding in metal-rich versus metal-poor clusters).
* *Fix:* Plot `score_lpv` distribution versus cluster [Fe/H] and show that the completeness of $\mathrm{score\_lpv} \ge 3$ candidates is uniform across metallicity.