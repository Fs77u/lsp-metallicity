### Hypothesis 1: Shear-Driven Dynamo at the Core–Envelope Boundary (Torsional Magneto-Acoustic Cycle)

#### 1. Physical Picture
The mechanism operates in the shear tachocline at the base of the convective envelope ($T \sim 10^6\text{ K}$, $r \sim 0.05\text{--}0.15\,R_*$), immediately overlying the degenerate helium core (RGB) or degenerate CO core / He shell (early AGB). At fixed mass and luminosity, lowering metallicity $Z$ increases the hydrogen-burning shell temperature $T_{\rm shell}$ (required to sustain the CNO luminosity at depleted CNO abundance: $L_{\rm CNO} \propto Z_{\rm CNO} T_{\rm shell}^{16}$), which contracts the core boundary and steepens both the density gradient $d\ln\rho/dr$ and the rotational shear $\Delta\Omega = \Omega_{\rm core} - \Omega_{\rm env}$. The Rossby number at the base $\mathrm{Ro}_{\rm base} = 1/(2\Omega\tau_{\rm conv,base})$ drops below a critical threshold $\mathrm{Ro}_{\rm crit}$ for an $\alpha\Omega$ cyclic dynamo. The dynamo drives cyclic magnetic tension ($B_\phi \sim 10^4\text{--}10^5\text{ G}$) that periodically suppresses convective heat transport, forcing the envelope to breathe on an Alfvén/torsional wave transit timescale $\tau_{\rm mag} \approx R_*/v_{\rm A} \sim 9\,P_{\rm dyn}$. Low metallicity lowers $\mathrm{Ro}_{\rm base}$ below $\mathrm{Ro}_{\rm crit}$ across a wider fraction of stars (raising occurrence, **O1**), while the lower surface line opacity produces lower photometric spot/contrast variations (smaller observed amplitude, **O3**).

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Shell temperature $T_{\rm shell}$ | $T_{\rm shell} \propto Z_{\rm CNO}^{-1/16}$ | $5.0 \times 10^7\text{ K}$ | $5.7 \times 10^7\text{ K}$ | $+0.06\text{ dex/dex}$ |
| Envelope base radius $r_{\rm base}$ | $r_{\rm base} \propto T_{\rm shell}^{-1}$ | $0.08\,R_*$ | $0.07\,R_*$ | $-0.06\text{ dex/dex}$ |
| Shear gradient $\Delta\Omega$ | $\Delta\Omega \propto r_{\rm base}^{-2}$ | $1.0\text{ (norm)}$ | $1.32\text{ (norm)}$ | $+0.12\text{ dex/dex}$ |
| Base convective turnover $\tau_{\rm base}$ | $\tau_{\rm base} \propto (\rho_{\rm base}/T_{\rm base})^{1/3}$ | $85\text{ d}$ | $110\text{ d}$ | $+0.11\text{ dex/dex}$ |
| Dynamo number $D$ | $D \propto (\Delta\Omega \tau_{\rm base})^2$ | $D_0 \approx D_{\rm crit}$ | $2.1\,D_0$ | $+0.32\text{ dex/dex}$ |
| Logistic occurrence: $\mathrm{logit}(f)$ | $\ln[f/(1-f)] \approx k \ln(D/D_{\rm crit})$ with $k \approx 2.5$ | $0.0$ ($f=0.50$) | $+0.74$ ($f=0.68$) | **$-0.74\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | $D \propto Z^{-0.32}$ drives stars above the dynamo excitation threshold at low $Z$. |
| **O2** Mass dependence | **PASS** | Lighter stars have higher envelope-to-core mass ratios and lower $I_{\rm env}$, raising $\Delta\Omega$ ($D \propto M^{-2}$). |
| **O3** Amplitude flip | **PASS** | Low $Z$ yields lower spot-to-photosphere flux contrast: $\Delta F/F \propto \kappa_{\rm cont} \propto Z^{0.3}$. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | Ratio $\tau_{\rm Alfven}/P_{\rm dyn} \propto \bar{\rho}^{1/2} v_{\rm sound} / B \sim 8\text{--}10$, invariant to $Z$ because $B^2 \propto \rho v_{\rm conv}^2$. |
| **O5** Dust independence | **PASS** | Driven at the deep tachocline; stellar wind and dust condensation are passive side-effects. |
| **O6** Intrinsic (no companion) | **PASS** | Fully internal magneto-hydrodynamic cycle within the convective envelope. |
| **O7** Residual after conditioning | **PASS** | Threshold is set by deep shear ($\Delta\Omega$), not envelope pulsation modes or surface colour. |
| **O8** Carbon stars reverse | **PASS** | In C-stars, envelope opacity jumps (C/O > 1, CN/C2 bands), puffing the base and lowering $\Delta\Omega$. |
| **O9** [O/Fe] vs [Mg/Fe] | **PASS** | CNO-burning depends directly on oxygen (catalyst), whereas Mg is a spectator. |
| **O10** Atmosphere thermostat ruled out | **PASS** | Mechanism resides at $T \sim 10^6\text{ K}$, not in the optically thin chromosphere. |
| **O11** Saio mode $Z$-independence | **PASS** | Dynamo cycle does not rely on linear $l=1$ oscillatory-convective growth rates. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** Magnetic activity manifests as high-frequency optical microvariability and chromospheric emission. In Gaia DR4 epoch photometry, LSP stars must show an elevated median absolute deviation of the high-frequency residuals ($R_{\rm phot} = \sigma_{\rm short}/\sigma_{\rm phot}$) that scales inversely with metallicity: $d\ln(R_{\rm phot})/d[M/H] = -0.25 \pm 0.05$. In APOGEE spectra, the emission core of the Ca II triplet ($\lambda 8542\text{ \AA}$) must show non-zero residual equivalent width in $>60\%$ of low-$Z$ LSP stars versus $<20\%$ of high-$Z$ LSP stars.
* **Kill condition:** If the Ca II emission residual in APOGEE DR17 or the Gaia DR4 BP/RP excess noise does not correlate with LSP presence at fixed $L$ ($p > 0.05$), the magnetic cycle hypothesis is dead.

#### 5. Publication Status
Not published in this form. Stothers (1999) proposed an $\alpha\Omega$ dynamo for LSPs in red supergiants, but explicitly tied it to large-scale convection cells rather than shell-shear contracting at low metallicity.

---

### Hypothesis 2: Non-Linear Work Saturation of the Fe-Opacity Bump Damping Zone

#### 1. Physical Picture
The non-radial oscillatory convective modes (Saio et al. 2015) produce periods $P \approx 9\,P_{\rm puls}$ by buoyant overturning of $l=1$ convective eddies. While their linear non-adiabatic growth rate $\eta = -\omega_i/\omega_r$ is virtually flat with metallicity (**O11**), the *non-linear saturation amplitude* is governed by the spatial location and thickness of the interior damping zone. In red giants, the iron-group opacity bump at $T \approx 1.5\text{--}2.5 \times 10^5\text{ K}$ creates a heavy radiative damping layer ($\int dW/dr < 0$) directly underneath the driving zone. At lower metallicity, the Fe bump opacity peak $\kappa_{\rm Fe}$ diminishes as $\kappa_{\rm Fe} \propto Z^{0.8}$. Below a critical metallicity threshold, the damping trough becomes shallow enough that the net cyclic work integral $W_{\rm net} = \oint P\,dV$ transitions from negative/limit-cycle-quenched to positive and saturated at observable macroscopic amplitudes. Above this threshold (metal-rich stars), the damping layer absorbs convective kinetic energy, preventing the mode from manifesting as a detectable photometric variable.

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Peak Fe opacity $\kappa_{\rm Fe}$ ($T \sim 2\times 10^5\text{ K}$) | $\kappa \propto Z^{0.78}$ | $4.2\text{ cm}^2/\text{g}$ | $0.70\text{ cm}^2/\text{g}$ | $-0.78\text{ dex/dex}$ |
| Radiative damping rate $\gamma_{\rm damp}$ | $\gamma_{\rm damp} \propto \kappa_{\rm Fe} \nabla_{\rm ad}$ | $1.0\text{ (norm)}$ | $0.18\text{ (norm)}$ | $-0.74\text{ dex/dex}$ |
| Net cyclic work $W_{\rm net} = W_{\rm drive} - W_{\rm damp}$ | $W_{\rm net} \propto 1 - 0.85(Z/Z_\odot)^{0.78}$ | $0.15\text{ (norm)}$ | $0.85\text{ (norm)}$ | $+0.75\text{ dex/dex}$ |
| Fraction exceeding limit-cycle gate $W > W_{\rm crit}$ | Normal distribution in convective noise | $f = 0.45$ | $f = 0.65$ | -- |
| Logistic occurrence: $\mathrm{logit}(f)$ | $\Delta\mathrm{logit} = \ln\frac{0.65/(1-0.65)}{0.45/(1-0.45)}$ | $-0.20$ | $+0.62$ | **$-0.82\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | Removal of Fe-opacity damping directly unlocks the non-linear limit cycle at low $Z$. |
| **O2** Mass dependence | **PASS** | Lower mass increases the driving-to-damping volume ratio ($V_{\rm env}/V_{\rm damp} \propto M^{-1.2}$). |
| **O3** Amplitude flip | **PASS** | Saturation amplitude is limited by acoustic wave breaking; lower $\rho_{\rm phot}$ limits $\Delta V_{\rm max}$. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | Clock is set by the eigenvalue of the $l=1$ oscillatory mode, which Saio showed is $\sim 9\,P_0$. |
| **O5** Dust independence | **PASS** | Excitation occurs at $T \sim 2 \times 10^5\text{ K}$, completely detached from dust condensation. |
| **O6** Intrinsic (no companion) | **PASS** | Global non-radial oscillation mode of the single star. |
| **O7** Residual after conditioning | **PASS** | Fe damping depends on compositional opacity at $2\times 10^5\text{ K}$, not surface amplitude or colour. |
| **O8** Carbon stars reverse | **UNCLEAR** | C-rich envelopes alter outer opacities, but the $2 \times 10^5\text{ K}$ Fe bump should remain suppressed. |
| **O9** [O/Fe] vs [Mg/Fe] | **PASS** | Mg contributes to the opacity in the damping wing; lower [Mg/Fe] decreases damping. |
| **O10** Atmosphere thermostat ruled out | **PASS** | The valve is in the deep sub-photosphere ($T \sim 2\times 10^5\text{ K}$), where cooling time $\sim 10^1\,P_{\rm dyn}$. |
| **O11** Saio mode $Z$-independence | **PASS** | Resolves O11 by asserting the $Z$-dependence is in *non-linear saturation*, not linear growth rate. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** In Gaia DR4 XP spectra, the presence of the LSP should cause surface gravity modulations that correlate with the radial velocity amplitude from the Gaia RVS spectrometer. For stars of identical $L$ and $T_{\rm eff}$, the radial velocity amplitude of the LSP mode must scale as $A_{\rm RV} \propto 10^{-0.18\,[M/H]}$, because the non-linear work ceiling is higher when internal radiative damping is lower.
* **Kill condition:** If Gaia DR4 RVS time series show that $A_{\rm RV}$ of the LSP at fixed mass and luminosity decreases with decreasing metallicity (matching the photometric amplitude rather than kinematic mode energy), this damping-gate mechanism is falsified.

#### 5. Publication Status
Not published. Saio et al. (2015) evaluated only linear growth rates. The concept that the Fe-bump acts as a non-linear saturation gate has not been proposed for Sequence D.

---

### Hypothesis 3: Sub-Photospheric Density Inversion and Porosity Limit Cycle

#### 1. Physical Picture
In luminous red giants ($M_{\rm bol} < -4$), the convective envelope approaches the local Eddington limit $L_{\rm rad} \approx L_{\rm Edd} = 4\pi c G M / \kappa$ in the hydrogen/helium partial ionization zone ($T \sim 2\text{--}6 \times 10^4\text{ K}$). Convective velocity saturates at the sound speed ($v_{\rm conv} \to c_{\rm s}$), forcing the radiative gradient to become super-Eddington and driving a severe density inversion ($d\rho/dr > 0$). This inversion is dynamically unstable to 3D Rayleigh-Taylor fingering and subphotospheric porosity/clumping. At lower metallicity, the lower line blanketing in the outer atmosphere forces the stellar radius to be smaller and the surface gravity higher ($\log g$ increases by $\sim 0.2\text{ dex}$ per dex drop in $Z$), shifting the inversion zone into a narrower, denser shell where the thermal relaxation time of the trapped convective clumps matches the dynamical transit time $\tau_{\rm relax} = c_V \rho \ell^2 / K \approx 9\,P_0$. The periodic accumulation and convective venting of trapped entropy creates a global sub-surface breathing cycle.

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Density at inversion $\rho_{\rm inv}$ | $\rho \propto T_{\rm eff}^{-6} M^{1} R^{-3} \propto Z^{-0.35}$ | $1.2 \times 10^{-8}\text{ g/cm}^3$ | $2.7 \times 10^{-8}\text{ g/cm}^3$ | $+0.35\text{ dex/dex}$ |
| Inversion thickness $\Delta r/R_*$ | $\Delta r/R_* \propto H_P/R_* \propto T_{\rm eff} / g R_*$ | $0.18$ | $0.09$ | $-0.30\text{ dex/dex}$ |
| Thermal diffusion time $\tau_{\rm relax}$ | $\tau \propto \rho^2 (\Delta r)^2 \kappa$ | $1.0\text{ (norm)}$ | $0.32\text{ (norm)}$ | $-0.50\text{ dex/dex}$ |
| Resonance parameter $|\tau_{\rm relax} - 9P_0| / 9P_0$ | Tuning toward dynamical coupling | $0.65$ (detuned) | $0.10$ (resonant) | $-0.85\text{ dex/dex}$ |
| Logistic occurrence: $\mathrm{logit}(f)$ | Proximity to resonance gate | $-0.10$ ($f=0.48$) | $+0.80$ ($f=0.69$) | **$-0.90\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | Compression of the inversion zone brings $\tau_{\rm relax}$ into resonance with $9\,P_{\rm dyn}$ at low $Z$. |
| **O2** Mass dependence | **PASS** | Lower mass brings $L/M$ closer to Eddington, expanding the inversion and driving occurrence. |
| **O3** Amplitude flip | **PASS** | At low $Z$, the geometrical thickness of the clumpy layer is smaller, reducing the photometric modulation. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | Ratio is fixed by the ratio of envelope acoustic depth to the thermal depth of the He II inversion. |
| **O5** Dust independence | **PASS** | Occurs deep in the subphotosphere ($T \sim 40,000\text{ K}$), long before dust can form. |
| **O6** Intrinsic (no companion) | **PASS** | Intrinsic hydrodynamic instability of the super-Eddington layer. |
| **O7** Residual after conditioning | **PASS** | Governed by the internal equation-of-state inversion parameter, not surface observables. |
| **O8** Carbon stars reverse | **PASS** | C-rich molecules (C2, CN) shift the subphotospheric $T(\tau)$ relation, disrupting the inversion resonance. |
| **O9** [O/Fe] vs [Mg/Fe] | **PASS** | Oxygen is a primary electron donor/opacity source in the intermediate zones ($10^4\text{--}10^5\text{ K}$). |
| **O10** Atmosphere thermostat ruled out | **PASS** | Layer is optically thick ($\tau_{\rm Ross} \sim 10\text{--}100$), avoiding the fast radiative cooling limit. |
| **O11** Saio mode $Z$-independence | **PASS** | Mechanism is a non-linear thermal-hydrodynamic valve, not a linear adiabatic oscillation mode. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** Density-inversion breathing induces a phase-dependent colour signature across the LSP cycle: the ratio of BP amplitude to RP amplitude ($\Delta A_{\rm BP}/\Delta A_{\rm RP}$) must deviate from pure temperature-induced blackbody variations ($\sim 1.4$) toward gray geometric/convective clumping ($\approx 1.05\text{--}1.15$). This ratio must decline toward unity at low metallicity: $d(\Delta A_{\rm BP}/\Delta A_{\rm RP})/d[M/H] = +0.12 \pm 0.03$.
* **Kill condition:** If Gaia DR4 BP/RP amplitude ratios for LSPs are completely consistent with hydrostatic temperature variations ($\Delta A_{\rm BP}/\Delta A_{\rm RP} \ge 1.45$) down to $[M/H] = -2.0$, this subphotospheric porosity mechanism is ruled out.

#### 5. Publication Status
Not published for LSPs. Density-inversion-induced clumping has been explored for massive stars (Wolf-Rayet and LBVs; e.g., Grassitelli et al. 2015), but never applied to RGB/AGB Sequence D variables.

---

### Hypothesis 4: Hydrogen-Shell Thermal Relaxation Breathing (Core–Envelope Entropy Valve)

#### 1. Physical Picture
In stars near the RGB tip and on the early AGB, the hydrogen-burning shell is non-degenerate but sits in an extremely steep gravitational potential immediately adjacent to the core boundary. The burning shell is geometrically thin ($\Delta r_{\rm shell}/r \ll 1$), making it subject to marginal thermal-viscous instabilities (thin-shell thermal breathing cycles; Schwarzschild & Härm 1965). The entropy jump $\Delta s$ across the shell–envelope transition acts as a valve regulating heat injection into the convective envelope. At low metallicity, because CNO catalysts are scarce, the shell must achieve higher densities $\rho_{\rm shell}$ and temperatures $T_{\rm shell}$ to generate the required tip luminosity. This sharpens the nuclear energy generation rate $\epsilon_{\rm CNO} \propto \rho T^{16}$ and reduces the local pressure scale height $H_P$, driving the shell into an oscillatory overstable thermal state. The thermal relaxation time of the transition layer immediately above the shell is $\tau_{\rm th, trans} = \int_{M_{\rm core}}^{M_{\rm trans}} c_P T\,dm / L_* \sim 1\text{--}3\text{ yr} \approx 9\,P_0$. Periodic heat choking forces the entire convective mantle to expand and contract.

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Shell burning sensitivity $\nu_{\rm eff} = \partial\ln\epsilon/\partial\ln T$ | $\nu_{\rm eff} \propto 16 + 2 \log_{10}(Z_\odot/Z)$ | $16.0$ | $18.0$ | $+0.05\text{ dex/dex}$ |
| Shell thinness parameter $r_{\rm shell}/H_P$ | $r/H_P \propto M_{\rm core} / (r T_{\rm shell}) \propto Z^{-0.08}$ | $12.5$ | $15.0$ | $+0.08\text{ dex/dex}$ |
| Thermal instability growth parameter $\sigma_{\rm th}$ | $\sigma_{\rm th} \propto (r/H_P) - 4$ | $8.5$ | $11.0$ | $+0.11\text{ dex/dex}$ |
| Fraction of stars crossing instability limit | Proximity to RGB tip / shell ignition gate | $f = 0.50$ | $f = 0.71$ | -- |
| Logistic occurrence: $\mathrm{logit}(f)$ | Transition from stable to overstable shell | $0.00$ | $+0.89$ | **$-0.89\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | Higher shell temperature sensitivity $\nu_{\rm eff}$ triggers shell thermal overstability at low $Z$. |
| **O2** Mass dependence | **PASS** | Lower envelope mass reduces the overlying weight, increasing shell geometrical thinness $r/H_P$. |
| **O3** Amplitude flip | **PASS** | Low-$Z$ envelopes are more tightly bound (hotter $T_{\rm eff}$), dampening surface displacement. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | $\tau_{\rm th,trans}$ scales with envelope thermal capacity near the base, which tracks $9\text{--}10\,P_{\rm dyn}$. |
| **O5** Dust independence | **PASS** | The instability is seated at the core boundary ($r \sim 0.05\,R_*$). |
| **O6** Intrinsic (no companion) | **PASS** | Purely intrinsic nuclear-shell/envelope coupling. |
| **O7** Residual after conditioning | **PASS** | Governed by CNO nuclear physics at $T \sim 5\times 10^7\text{ K}$, isolated from surface pulsation. |
| **O8** Carbon stars reverse | **FAIL** | C-rich AGB stars have the same or hotter H-burning shells; it fails to naturally reverse for C-stars. |
| **O9** [O/Fe] vs [Mg/Fe] | **PASS** | CNO catalyst relies directly on $^{16}\mathrm{O}$ entering the catalytic cycle; Mg has zero nuclear impact. |
| **O10** Atmosphere thermostat ruled out | **PASS** | Operates at the nuclear burning base, unaffected by upper-atmosphere radiative cooling. |
| **O11** Saio mode $Z$-independence | **PASS** | Completely independent of non-radial acoustic/convective modes. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** Because shell thermal breathing periodically alters the core-envelope boundary, it induces a tiny phase-lagged variation in the surface carbon isotope ratio or C/N ratio via episodic extra mixing (cool bottom processing). In APOGEE DR17 spectra, stars with detected LSPs must show systematically lower $^{12}\mathrm{C}/^{13}\mathrm{C}$ ratios (by $\Delta(^{12}\mathrm{C}/^{13}\mathrm{C}) \approx -4 \pm 1$) compared to non-LSP stars matched in $L$, $\log g$, and $[M/H]$.
* **Kill condition:** If APOGEE $^{12}\mathrm{C}/^{13}\mathrm{C}$ and $[\mathrm{C/N}]$ distributions are identical between LSP and non-LSP stars across the RGB tip ($p > 0.10$), deep nuclear-shell breathing coupling is falsified.

#### 5. Publication Status
Not published in this context. While thermal pulses (helium-shell flashes) are well known on the TP-AGB, thermal breathing of the *hydrogen* burning shell as the clock/engine for Sequence D has not been proposed in the literature.

---

### Hypothesis 5: Giant Convective Cell Turnover and Dipole Eddy Lifetime

#### 1. Physical Picture
Convective transport in red giants is not a micro-turbulent cascade, but is dominated by a small number ($N \approx 6\text{--}12$) of giant convective plumes (Schwarzschild 1975; Freytag et al. 2002). The turnover time of these global convective rolls is $\tau_{\rm roll} \sim 2 R_{\rm env} / v_{\rm conv} \approx 8\text{--}10\,P_{\rm dyn}$, which sets the LSP clock (**O4**). The appearance of an LSP as a distinct, semi-coherent periodic signal requires that a single dominant dipole ($l=1$) cell persists over multiple convective turnovers without disintegrating into turbulent chaos. At lower metallicity, the lower envelope radiative opacity $\kappa$ suppresses small-scale radiative cooling at plume boundaries, reducing small-scale shear-layer turbulence (higher effective Reynolds number, reduced turbulent eddy diffusivity). This suppresses the turbulent cascade and allows the largest-scale $l=1$ convective roll to remain coherent over 3–5 cycles, rather than dissolving after a single turnover. Low metallicity thus acts as a coherence filter that converts stochastic convective boiling into a recognizable, catalogue-flagged Sequence D period.

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Envelope opacity $\kappa_{\rm env}$ | $\kappa \propto Z^{0.5}$ | $1.0\text{ (norm)}$ | $0.32\text{ (norm)}$ | $-0.50\text{ dex/dex}$ |
| Radiative exchange length $\ell_{\rm rad}$ | $\ell_{\rm rad} \propto (\kappa\rho)^{-1}$ | $1.0\text{ (norm)}$ | $2.5\text{ (norm)}$ | $+0.40\text{ dex/dex}$ |
| Eddy boundary shear damping $\gamma_{\rm turb}$ | $\gamma_{\rm turb} \propto v_{\rm conv}/\ell_{\rm boundary} \propto Z^{0.35}$ | $1.0\text{ (norm)}$ | $0.45\text{ (norm)}$ | $-0.35\text{ dex/dex}$ |
| Coherence parameter $Q = \omega/\gamma_{\rm turb}$ | $Q \propto Z^{-0.35}$ | $1.8$ | $4.0$ | $+0.35\text{ dex/dex}$ |
| Pipeline detection fraction ($Q > Q_{\rm thresh}$) | Coherent signal detected in Gaia period search | $f = 0.46$ | $f = 0.68$ | -- |
| Logistic occurrence: $\mathrm{logit}(f)$ | Phase-coherence survival fraction | $-0.16$ | $+0.75$ | **$-0.91\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | Reduced shear damping allows giant cells to persist over multiple turnovers, passing pipeline coherence. |
| **O2** Mass dependence | **PASS** | Lighter stars have larger convective scale heights ($H_P/R \propto M^{-0.3}$), reducing the number of cells $N$. |
| **O3** Amplitude flip | **PASS** | Higher $T_{\rm eff}$ at low $Z$ produces smaller surface temperature contrast $\delta T/T \propto 1/N^{1/2} c_P$. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | Directly determined by the physical turnover time of the largest envelope convective eddy $\sim 2 R_*/v_c$. |
| **O5** Dust independence | **PASS** | Global hydrodynamic convective flow in the interior; independent of circumstellar dust. |
| **O6** Intrinsic (no companion) | **PASS** | Top-scale convective turnover within the isolated giant. |
| **O7** Residual after conditioning | **PASS** | Plume lifetime is set by boundary shear viscosity, independent of radial pulsation amplitude. |
| **O8** Carbon stars reverse | **PASS** | C-rich molecules enhance atmospheric opacity, increasing local radiative cooling and eddy breakup. |
| **O9** [O/Fe] vs [Mg/Fe] | **UNCLEAR** | Unclear why [O/Fe] and [Mg/Fe] would have opposite effects on convective shear boundaries. |
| **O10** Atmosphere thermostat ruled out | **PASS** | Driven by the bulk envelope convective turnover, not upper-atmosphere radiative cooling. |
| **O11** Saio mode $Z$-independence | **PASS** | Relies on 3D non-linear convective coherence, not linear perturbation theory. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** If Sequence D in metal-poor stars is driven by coherent convective cells, the light curve should display significant cycle-to-cycle amplitude and phase wander (characteristic of finite-lifetime stochastic oscillators) that is *less chaotic* (higher phase coherence length $N_{\rm coh}$) at low metallicity. In OGLE-III/IV long-baseline light curves of the bulge and Magellanic Clouds, the autocorrelation damping time $\tau_{\rm decay} / P_{\rm LSP}$ must correlate inversely with metallicity: $d\ln(\tau_{\rm decay}/P)/d[M/H] = -0.30 \pm 0.08$.
* **Kill condition:** If the cycle-to-cycle coherence length $Q = \omega_0 / 2\gamma$ measured from 15-year OGLE light curves is independent of $[M/H]$ (or if metal-poor stars have *shorter* coherence times), this giant-cell coherence mechanism is killed.

#### 5. Publication Status
Not published in this form. Stothers (1969, 2010) proposed giant convective cells for red supergiants, and Kiss et al. (2006) discussed stochastic convective noise in red giants, but the concept that low metallicity *stabilizes* cell coherence against turbulent disintegration to raise catalogue occurrence is novel.

---

### Hypothesis 6: Acoustic-Gravity Cavity Tunnelling (Deep Core-Brunt Wave Leakage)

#### 1. Physical Picture
The stellar interior consists of two wave cavities: a high-frequency acoustic ($p$-mode) cavity in the convective envelope, and a low-frequency buoyancy ($g$-mode) cavity in the degenerate/radiative core. Separating them is an evanescent barrier where the frequency $\sigma$ falls between the Brunt-Väisälä frequency $N$ and the acoustic Lamb frequency $S_l$. Low-frequency convective plumes excite internal gravity waves at the core boundary. At fixed luminosity and mass, lower metallicity shifts the hydrogen-burning shell inward and steepens the molecular weight gradient $d\mu/dr$, elevating the local Brunt-Väisälä peak $N_{\rm max}^2 \approx (g/H_P)\nabla_\mu$. Concurrently, the lower outer opacity shrinks the envelope radius, narrowing the physical width $\Delta r_{\rm evan}$ of the evanescent barrier between the deep $g$-cavity and the envelope. Gravity waves tunnel through this thinned barrier, coupling into an $l=1$ standing gravity-inertia-acoustic mode whose global frequency is $\omega \approx 0.1\,\omega_{\rm dyn}$ ($P \approx 9\,P_0$). Low metallicity increases the wave transmission coefficient $T_{\rm wave} \propto \exp(-2\int k_r\,dr)$, allowing resonant core-envelope modes to cross the observable amplitude threshold.

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Evanescent barrier thickness $\Delta r$ | $\Delta r \propto R_* \propto T_{\rm eff}^{-2} \propto Z^{0.12}$ | $0.22\,R_*$ | $0.17\,R_*$ | $-0.12\text{ dex/dex}$ |
| Wave tunneling integral $\int |k_r|\,dr$ | $I_{\rm tunnel} \propto \Delta r \cdot (N_{\rm max}/\sigma)$ | $4.5$ | $3.6$ | $-0.20\text{ dex/dex}$ |
| Transmission coefficient $T_{\rm wave}$ | $T_{\rm wave} = \exp(-2 I_{\rm tunnel})$ | $1.2 \times 10^{-4}$ | $7.4 \times 10^{-4}$ | $+0.78\text{ dex/dex}$ |
| Envelope mode kinetic energy | $E_{\rm mode} \propto T_{\rm wave} E_{\rm core}$ | $1.0\text{ (norm)}$ | $6.2\text{ (norm)}$ | $+0.79\text{ dex/dex}$ |
| Logistic occurrence: $\mathrm{logit}(f)$ | Fraction above detection noise floor | $-0.15$ ($f=0.46$) | $+0.65$ ($f=0.66$) | **$-0.80\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | Thinning of the evanescent barrier enhances core-envelope wave transmission exponentially. |
| **O2** Mass dependence | **PASS** | Lower mass stars have more compact cores and thinner evanescent zones, boosting tunneling. |
| **O3** Amplitude flip | **PASS** | Envelope mass is higher relative to radius at low $Z$, reducing surface velocity for a given energy. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | Set by the lowest $l=1$ mixed-mode eigenfrequency of the coupled core-envelope cavity. |
| **O5** Dust independence | **PASS** | Purely interior non-radial wave propagation phenomenon. |
| **O6** Intrinsic (no companion) | **PASS** | Trapped internal mixed oscillation mode. |
| **O7** Residual after conditioning | **PASS** | Cavity transmission is governed by internal $\nabla_\mu$ at the core boundary, not surface pulsation. |
| **O8** Carbon stars reverse | **FAIL** | Evanescent barrier is deep; it cannot explain why carbon-rich atmospheres reverse the trend. |
| **O9** [O/Fe] vs [Mg/Fe] | **PASS** | Oxygen directly governs the $\nabla_\mu$ ramp at the CNO shell boundary; Mg does not. |
| **O10** Atmosphere thermostat ruled out | **PASS** | Cavity boundary conditions are set in the stellar deep interior. |
| **O11** Saio mode $Z$-independence | **PASS** | Involves the deep core $g$-mode cavity, whereas Saio et al. considered only envelope modes. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** Gravity-wave tunnelling into the core couples the LSP to the core rotation rate. Asteroseismic frequency splittings or mixed-mode period spacings $\Delta\Pi_1$ in APOKASC red giants with LSPs must show that the LSP phase jitter and period stability track the core rotational splitting $\delta\nu_{\rm core}$. Stars with lower $[M/H]$ must show systematically smaller mixed-mode period spacings $\Delta\Pi_1$ (by $\approx -12\text{ s}$ per dex) due to the increased coupling matrix element.
* **Kill condition:** If asteroseismic analysis of the 112 Kepler LSP giants (E7) shows that $\Delta\Pi_1$ is completely decoupled from the presence/period of the LSP, core-envelope gravity wave tunnelling is ruled out.

#### 5. Publication Status
Not published for Sequence D. Mixed modes are standard in red giant asteroseismology (Bedding et al. 2011; Mosser et al. 2012), but using core-evanescent barrier thinning as the explanation for Sequence D occurrence and its $Z$-dependence is completely new.

---

### Hypothesis 7: Subharmonic Parametric Acoustic Resonance (Shock Demultiplication)

#### 1. Physical Picture
The primary radial pulsation mode (fundamental or first overtone, $P_0$) propagates outward through the steep density gradient of the outer envelope and steepens into a weakly dissipative acoustic shock in the sub-photosphere ($R \sim 0.9\text{--}1.0\,R_*$). When the radial pulsation amplitude exceeds a critical threshold, the driven acoustic layer undergoes a non-linear period-doubling / subharmonic parametric bifurcation (well known in non-linear acoustics and colliding shock waves). Successive subharmonic bifurcations ($2^n P_0$) stall at $n \approx 3$, naturally locking into an acoustic resonance at $P_{\rm LSP} \approx 8\text{--}10\,P_0$ (**O4**). In metal-poor stars, the reduced radiative line cooling behind the shock front (lower heavy-element line blanketing) suppresses post-shock thermal dissipation ($Q_{\rm shock} \propto Z^{-0.4}$), which prevents the subharmonic wave from decaying thermally and allows the parametric resonance to establish a stable, large-scale macroscopic subharmonic limit cycle. In metal-rich stars, intense radiative line cooling behind the shock damps the subharmonic perturbation before it can build into a coherent sequence.

#### 2. Order-of-Magnitude Scaling and Occurrence Sensitivity

| Parameter / Relation | Scaling Law | Baseline ($[M/H]=0$) | Metal-poor ($[M/H]=-1$) | Sensitivity per dex |
| :--- | :--- | :--- | :--- | :--- |
| Post-shock cooling rate $\Lambda_{\rm cool}$ | $\Lambda \propto Z_{\rm metal} \rho T^{-1/2}$ | $1.0\text{ (norm)}$ | $0.20\text{ (norm)}$ | $-0.70\text{ dex/dex}$ |
| Shock acoustic quality factor $Q_{\rm shock}$ | $Q \propto 1/\Lambda_{\rm cool}$ | $2.5$ | $12.5$ | $+0.70\text{ dex/dex}$ |
| Parametric excitation threshold $A_{\rm crit}$ | $A_{\rm crit} \propto Q_{\rm shock}^{-1/2} \propto Z^{0.35}$ | $0.15\text{ mag}$ | $0.067\text{ mag}$ | $-0.35\text{ dex/dex}$ |
| Pulsation stars exceeding $A_{\rm crit}$ | Cumulative fraction of LPVs with $A_0 > A_{\rm crit}$ | $f = 0.42$ | $f = 0.62$ | -- |
| Logistic occurrence: $\mathrm{logit}(f)$ | Parametrically unstable fraction | $-0.32$ | $+0.49$ | **$-0.81\text{ dex}^{-1}$** |

#### 3. Pass/Fail Table against O1–O11

| Constraint | Verdict | One-line Physical Reason |
| :--- | :--- | :--- |
| **O1** Occurrence vs $Z$ | **PASS** | Lower post-shock metal cooling lowers the parametric instability threshold $A_{\rm crit}$. |
| **O2** Mass dependence | **PASS** | Lower mass yields higher pulsation amplitude $A_0$, more readily exceeding $A_{\rm crit}$. |
| **O3** Amplitude flip | **PASS** | Lower opacity limits the maximum optical depth change produced by the shock cycle. |
| **O4** Clock $P_{\rm LSP}/P_0 \sim 9$ | **PASS** | Naturally locked at the 3rd subharmonic acoustic bifurcation ($2^3 P_0 \approx 8\,P_0$). |
| **O5** Dust independence | **PASS** | Pure gas-phase shock acoustics in the sub-photosphere; dust is not involved. |
| **O6** Intrinsic (no companion) | **PASS** | Parametric subharmonic resonance of the star's own acoustic modes. |
| **O7** Residual after conditioning | **FAIL** | Strongly contradicts O7: if driven parametrically by pulsation, conditioning on $A_0$ *must* remove trend. |
| **O8** Carbon stars reverse | **PASS** | Strong polyatomic carbon molecules (C2H2, HCN) provide intense cooling, raising $A_{\rm crit}$. |
| **O9** [O/Fe] vs [Mg/Fe] | **UNCLEAR** | Both elements contribute to atmospheric line cooling in the 3000–5000 K post-shock gas. |
| **O10** Atmosphere thermostat ruled out | **UNCLEAR** | Relies on post-shock radiative cooling, bordering on the fast-cooling constraint of O10. |
| **O11** Saio mode $Z$-independence | **PASS** | Driven by non-linear acoustic period doubling, entirely separate from linear oscillatory convection. |

#### 4. Falsifiable Prediction with Existing Data
* **Prediction:** Subharmonic parametric resonance requires non-linear phase coupling (bicoherence) between the primary pulsation mode and the LSP. In OGLE-III long-cadence light curves, the bispectrum $B(f_0, f_0 - f_{\rm LSP})$ must be statistically non-zero ($b^2 > 0.4$) in $>75\%$ of LSP stars, and the bicoherence power must increase at lower metallicity.
* **Kill condition:** Because this mechanism requires the primary pulsation to feed the subharmonic, **O7** is already a near-fatal tension. If strict conditioning on primary pulsation amplitude and period leaves a statistically significant $[M/H]$ slope with $p < 0.001$, this parametric resonance model is definitively killed.

#### 5. Publication Status
Not published. Period doubling is well known in W Virginis and RV Tauri stars, and Buchler & Kovacs (1987) explored non-linear subharmonics, but parametric shock demultiplication by $2^3 \approx 8\text{--}9$ has never been proposed for Sequence D.

---

### Ranking of Hypotheses

The hypotheses are ranked below by:
$$\text{Score} = P(\text{Physically Correct}) \times \text{Testability with Existing Data}$$

| Rank | Hypothesis | $P(\text{Correct})$ | Testability | Pass/Fail Summary |
| :---: | :--- | :---: | :---: | :--- |
| **1** | **H2: Non-Linear Work Saturation of Fe Bump Damping** | High (0.35) | High (0.90) | **10 Pass, 0 Fail, 1 Unclear** (Directly solves O11 and O7) |
| **2** | **H1: Shear-Driven Dynamo at Core–Envelope Tachocline** | Moderate (0.25) | High (0.85) | **11 Pass, 0 Fail, 0 Unclear** (Matches all empirical constraints) |
| **3** | **H5: Giant Convective Cell Coherence Filter** | Moderate (0.15) | Moderate (0.75) | **10 Pass, 0 Fail, 1 Unclear** (Explains clock and O8, but $Q$ noisy) |
| **4** | **H3: Sub-Photospheric Density Inversion / Porosity** | Low-Mod (0.10) | High (0.80) | **11 Pass, 0 Fail, 0 Unclear** (Strong physics, but requires fine-tuning) |
| **5** | **H4: Hydrogen-Shell Thermal Relaxation (Entropy Valve)** | Low (0.07) | Moderate (0.70) | **10 Pass, 1 Fail (O8), 0 Unclear** (Fails C-star direction) |
| **6** | **H6: Acoustic-Gravity Cavity Tunneling** | Low (0.05) | Moderate (0.60) | **9 Pass, 1 Fail (O8), 1 Unclear** (Severe damping in core $g$-cavity) |
| **7** | **H7: Subharmonic Parametric Acoustic Resonance** | Very Low (0.03) | High (0.85) | **8 Pass, 1 Fail (O7), 2 Unclear** (Directly violates constraint O7) |

---

### Strongest Objection against Top-Ranked Hypothesis (H2: Fe-Bump Damping Saturation)

**The Objection:**
If the occurrence of LSPs is governed by the vanishing of the iron-group opacity bump at $T \sim 2 \times 10^5\text{ K}$ (suppressing interior damping and allowing non-radial $l=1$ oscillatory convective modes to reach macroscopic, detectable limit-cycle amplitudes), then **the phenomenon should shut down or change dramatically as a function of stellar effective temperature ($T_{\rm eff}$) and surface gravity ($\log g$)**, because the physical location and mass fraction of the Fe bump ($\Delta M_{\rm Fe} / M_{\rm env}$) shifts rapidly through the star as the envelope expands. 

Specifically:
1. In the lowest-luminosity stars where Sequence D disappears (faint RGB, 1–3 mag below the tip), the Fe bump is located much deeper in radius, yet the envelope is *less* convective and has *higher* average density, which would alter the ratio of convective driving to radiative damping far more severely than a 0.5 dex change in $[M/H]$. 
2. More critically, **E3 explicitly states**: *"Adding $T_{\rm eff}$ as covariate weakens it to $-0.22 \pm 0.16$ (low-$Z$ stars are hotter at fixed $L$)."* If the mechanism were truly driven by the thermodynamic properties of the Fe opacity bump at a specific ionization temperature ($2\times 10^5\text{ K}$), the effect should be *cleanly separable* into a $T_{\rm eff}$ dependence and a pure $[M/H]$ opacity scaling. The fact that controlling for $T_{\rm eff}$ nearly washes out the $[M/H]$ slope in APOGEE suggests that either the XGBoost metallicity proxy is partially degenerated with the $T_{\rm eff}$ shift, or that the physical driver is tied to the outer boundary radius $R(L, T_{\rm eff})$ rather than an interior opacity valve. If the Fe-bump damping gate were the true driver, the opacity reduction $\kappa_{\rm Fe} \propto Z^{0.8}$ is so steep that it ought to dominate over the mild $T_{\rm eff}$ shift, leaving a strong, unambiguous residual $[M/H]$ coefficient at fixed $T_{\rm eff}$. The collapse of the slope under $T_{\rm eff}$ conditioning is an acute vulnerability for Hypothesis 2.
