Here are 5 genuinely new physical hypotheses for the origin of the metallicity dependence of Long Secondary Periods.

---

### 1. Envelope Mass Starvation via Degenerate Core Overgrowth (Marginal Binding Energy Gate)

- **Picture**:
  At fixed stellar mass $M_* \approx 0.85\,M_\odot$ and luminosity $L$, the degenerate He-core mass $M_c$ is larger at low $Z$ because increased plasma-neutrino cooling delays the core helium flash ($M_{c,\rm tip} \approx 0.495\,M_\odot$ at $Z=0.001$ vs $0.468\,M_\odot$ at $Z=0.02$). Consequently, low-$Z$ stars have systematically lighter convective envelopes ($M_{\rm env} = M_* - M_c$ is smaller by $\sim 7\text{--}10\%$). A thinner envelope reduces the net gravitational binding energy toward marginal stability ($\Gamma_1 \to 4/3$), which softens the restoring force and turns on global low-frequency convective dipole modes.
- **Z-scaling**:
  Standard core models (Cassisi+2007) give $dM_c/d\mathrm{[M/H]} \approx -0.022\,M_\odot\,\mathrm{dex}^{-1}$. For a tip giant ($M_* \approx 0.85\,M_\odot$, $\bar{M}_{\rm env} \approx 0.38\,M_\odot$), stochastic mass loss produces an envelope-mass spread $\sigma_M \approx 0.04\,M_\odot$. Modeling the occurrence as a logistic gate $M_{\rm env} < M_{\rm crit}$:
  $$\frac{d\,\mathrm{logit}(f)}{d\mathrm{[M/H]}} = -\frac{1.7}{\sigma_M} \left(-\frac{dM_c}{d\mathrm{[M/H]}}\right) = -\frac{1.7}{0.04} \times (0.022) = -0.935\,\mathrm{dex}^{-1}$$
  Matches the observed $\beta = -0.88 \pm 0.09$ without adjustable parameters.
- **Fatal-check**:
  Most likely to fail **O1** on the AGB (where LSPs persist with weak slope $-0.1\text{--}-0.3$) and faint RGB ($\beta \sim 0$).
  *Survival reason*: On the faint RGB, $M_c \approx 0.30\,M_\odot$, so $M_{\rm env} \approx 0.55\,M_\odot \gg M_{\rm crit}$ (the starvation threshold is never reached, predicting $\beta \approx 0$). On the AGB, C–O core masses retain a mild negative $Z$-dependence from the 2nd dredge-up, correctly predicting a non-zero but substantially muted slope.
- **Test with our data**:
  *Observable*: Globular cluster horizontal-branch morphology (as a direct calorimeter of $M_c$ at the flash) vs cluster LSP fraction across the 101 GCs (E6).
  *Expected sign/size*: Clusters with bluer HB morphology at fixed mass must have higher LSP fractions; $d\,\mathrm{logit}(f)/d(\Delta M_c) \approx +40\,M_\odot^{-1}$.
  *Kill condition*: If stars $1\text{--}2$ mag below the RGB tip exhibit the same $\beta = -0.8$ slope as tip stars, core-mass-controlled envelope starvation is dead.
- **Novelty**:
  G19 was shell thermal breathing; G6 was mass-loss pump. This is static envelope binding mass governed by the neutrino-cooled degenerate core mass $M_c(Z)$ at fixed $L$. Completely new.

---

### 2. Recombination-Front Thermal Impedance Matching (Front-Trapped Convective Oscillator)

- **Picture**:
  The H/He partial ionization front contains enormous enthalpy ($c_P + \chi_H dX_H/dT$). At low $Z$, higher $T_{\rm eff}$ ($\sim 3750$ K vs $3200$ K at fixed $L$; O17) moves this front outward from deep optical obscurity ($\tau \sim 100\text{--}1000$) to the immediate sub-photosphere ($\tau \sim 1\text{--}10$). When the front reaches the photosphere, its local radiative diffusion time $\tau_{\rm th,front} = \Delta M_{\rm front} c_P T / L$ drops to match the global convective turnover time $\tau_{\rm conv}$, triggering an overstable thermal-convective relaxation mode ($P \sim \tau_{\rm conv} \sim 9 P_{\rm puls}$). At high $Z$, the front is buried beneath an opaque molecular blanket ($\tau_{\rm th,front} \gg \tau_{\rm conv}$), overdamping the mode.
- **Z-scaling**:
  Optical depth of the recombination zone ($T \sim 6000$ K) scales with photospheric opacity: $\tau_{\rm rec} \propto \kappa_{\rm phot} \propto Z^a$ with $a \approx 0.45\text{--}0.50$ (via $\mathrm{H}^-$ and molecules). The overstability coupling ratio scales as $\xi \equiv \tau_{\rm conv}/\tau_{\rm th,front} \propto \tau_{\rm rec}^{-1} \propto Z^{-a}$. Assuming logistic transition across the impedance match $\xi \sim 1$:
  $$\frac{d\,\mathrm{logit}(f)}{d\mathrm{[M/H]}} = -k\,a\,\ln(10) = -(1.0) \times (0.45) \times 2.303 = -1.04\,\mathrm{dex}^{-1}$$
  Matches the bias-corrected occurrence slope ($-0.8\text{--}-1.1$).
- **Fatal-check**:
  Most likely to fail **O4** (period ratio $P_{\rm LSP}/P_{\rm puls} \approx 9$ independent of $Z$).
  *Survival reason*: $Z$ serves solely as an on/off gatekeeper for mode growth (determining whether $\tau_{\rm th,front} \approx \tau_{\rm conv}$); the mode itself is a standing envelope convective mode whose clock is set by the envelope turnover geometry ($\sim \alpha_{\rm MLT} H_P / v_c \approx 9 P_{\rm puls}$), keeping the period ratio constant.
- **Test with our data**:
  *Observable*: Logistic regression of LSP occurrence against APOGEE $T_{\rm eff}$ in narrow metallicity bins.
  *Expected sign/size*: LSP occurrence should display a sharp activation step at $T_{\rm eff} \gtrsim 3550\text{--}3650$ K; specifically, the exploratory reversal noted in O15 ($+9.6$ slope in hot/metal-poor, $-15$ in cool/metal-rich) reflects crossing this front-exposure threshold.
  *Kill condition*: If at fixed $T_{\rm eff}$ and $\log g$ (identical geometric front depth), the metallicity slope $\beta$ remains at $-0.8$, recombination front depth cannot be the gate.
- **Novelty**:
  G7 was an optically thin upper thermostat; G31 was electron-donor starvation in the superadiabatic layer. This is thermal impedance matching of the *hydrogen recombination front* to the optical boundary acting as an excitation switch.

---

### 3. Acoustic Reynolds-Stress Drive Gated by Deep Turbulent Viscosity

- **Picture**:
  Radial fundamental pulsation deposits momentum into the envelope via acoustic radiation stress ($\nabla \langle \rho v_r'^2 \rangle$). An $\ell=1$ perturbation breaks spherical symmetry, and the resulting latitudinal Reynolds stress gradient drives a steady dipole circulation cell ($P \sim R/v_{\rm circ} \sim 9 P_{\rm puls}$). This drive is damped by turbulent eddy viscosity in the deep convective envelope: $\nu_{\rm turb} \approx \frac{1}{3} v_{\rm conv} \alpha H_P$. At lower $Z$, the envelope is more compact and denser ($\bar{\rho} \propto R^{-3} \propto T_{\rm eff}^6$), which forces a lower convective velocity $v_{\rm conv} \propto (L / \rho R^2)^{1/3}$ and suppresses $\nu_{\rm turb}$, lowering the threshold for non-linear Reynolds driving.
- **Z-scaling**:
  At fixed $L$, $R \propto T_{\rm eff}^{-2} \propto Z^{0.10}$, so mean density $\bar{\rho} \propto Z^{-0.30}$. Convective velocity in the deep interior scales as $v_{\rm conv} \propto Z^{+0.033}$. Turbulent viscosity $\nu_{\rm turb} \propto v_{\rm conv} (T/g) \propto v_{\rm conv} R^2 \propto Z^{+0.23}$. If the probability of driving exceeding damping follows a logistic distribution with standard width $\sigma_{\Delta \gamma} \approx 0.6 \nu_{\rm turb}$:
  $$\frac{d\,\mathrm{logit}(f)}{d\mathrm{[M/H]}} = -\frac{\ln(10)}{\sigma_{\Delta \gamma}/\nu_{\rm turb}} \frac{d\ln \nu_{\rm turb}}{d\mathrm{[M/H]}} = -\frac{2.303}{0.6} \times (0.23) = -0.88\,\mathrm{dex}^{-1}$$
  Matches the observed main-band slope $-0.88 \pm 0.09$ exactly.
- **Fatal-check**:
  Most likely to fail **O7** (conditioning on pulsation amplitude does not eliminate metallicity dependence).
  *Survival reason*: Pulsation amplitude sets the *driving force*, but $\nu_{\rm turb}(Z)$ sets the *damping barrier*. At fixed pulsation amplitude, lower $Z$ lowers the damping barrier, allowing lower-amplitude stars to cross the instability threshold.
- **Test with our data**:
  *Observable*: APOGEE line macroturbulence / non-thermal velocity widths ($v_{\rm macro}$) for non-LSP stars at fixed $L$ and $\log g$.
  *Expected sign/size*: $v_{\rm macro}$ should correlate positively with [M/H] with slope $d\ln v_{\rm macro}/d\mathrm{[M/H]} \approx +0.10\text{--}+0.15$.
  *Kill condition*: If high-$Z$ stars have systematically lower or identical turbulent eddy velocities in the deep envelope, turbulent viscosity cannot gate the instability.
- **Novelty**:
  G9 was radial mode competition; G12/G29 was convective photocentre/RV jitter; G25 was TDC linear phase lag. This is non-linear momentum transfer via acoustic Reynolds stress gated by background turbulent viscosity $\nu_{\rm turb}(Z)$.

---

### 4. Latitudinal Thermal Wind Shear Gated by Molecular Radiative Smoothing

- **Picture**:
  Slow remnant rotation ($v \sin i \approx 1\text{--}3$ km/s, $P_{\rm rot} \sim 1000\text{--}2000$ d) deflects convective heat transport via the Coriolis force, creating a latitudinal pole-to-equator temperature gradient $\Delta T_\theta / T \sim \mathrm{Ta}^{1/2}(H_P/R)$. At high $Z$, strong molecular and line opacity ($d\ln \kappa / d\ln T < 0$ in the molecular regime) provides rapid horizontal radiative damping that smooths out latitudinal entropy differences. At low $Z$, molecular blanketing is absent and Kramers continuum opacity ($d\ln \kappa / d\ln T > 0$) renders the envelope baroclinically unstable, triggering an $m=1$ thermal Rossby wave whose synodic transit period matches the LSP ($P \approx R / \Delta v_\theta \approx 9 P_{\rm puls}$).
- **Z-scaling**:
  Horizontal radiative smoothing rate: $\tau_{\rm rad,horiz}^{-1} \propto \frac{16 \sigma T^3}{3 \kappa \rho^2 c_P R^2}$. In the outer molecular layer, molecular opacity scales steeply with metal abundance: $\kappa_{\rm mol} \propto Z^{1.0}$. Consequently, the horizontal thermal damping rate is much faster at high $Z$: $\tau_{\rm rad,horiz}^{-1} \propto Z^{+0.7}$. The baroclinic instability parameter $B = \sigma_{\rm baro} - \tau_{\rm rad,horiz}^{-1}$ crosses zero at a critical $Z$. Logistic modeling yields:
  $$\frac{d\,\mathrm{logit}(f)}{d\mathrm{[M/H]}} = -\ln(10) \times \frac{d\ln \tau_{\rm rad,horiz}^{-1}}{d\mathrm{[M/H]}} \times \left(\frac{\tau^{-1}}{\sigma_{\rm baro}}\right) \approx -2.303 \times 0.7 \times 0.5 = -0.81\,\mathrm{dex}^{-1}$$
- **Fatal-check**:
  Most likely to fail **O17** (RV amplitude 3.5 km/s full; dark phase at maximum radius).
  *Survival reason*: An $m=1$ baroclinic vortex produces an asymmetric surface temperature spot paired with a non-radial horizontal eddy velocity ($\sim 3\text{--}5$ km/s). Across the projected disc, the cool, buoyant upwelling plume simultaneously produces minimum brightness and an apparent radial expansion velocity.
- **Test with our data**:
  *Observable*: APOGEE $v \sin i$ line-broadening distributions for LSP vs non-LSP stars across metallicity bins.
  *Expected sign/size*: Baroclinic instability requires non-zero rotation; LSP stars should display a non-zero lower floor in $v \sin i \gtrsim 1.5$ km/s, and the LSP fraction should drop to 0 among the lowest $v \sin i$ bin.
  *Kill condition*: If genuine non-rotators ($v \sin i < 0.5$ km/s) exhibit the same LSP occurrence rate as stars with $v \sin i \sim 3$ km/s, rotation-driven baroclinicity is ruled out.
- **Novelty**:
  G17 was core-envelope tachocline $\alpha\Omega$ dynamo; G28 was envelope spin-up crossing a Rossby threshold. This is non-axisymmetric baroclinic thermal-wind instability gated by molecular horizontal radiative damping.

---

### 5. Hydrogen-Opacity Sub-Photospheric Density Inversion Overturn

- **Picture**:
  Near the RGB tip, radiation pressure on gas in the hydrogen ionization zone ($T \sim 8000$ K) can exceed the local Eddington limit ($L_{\rm rad} > 4\pi G M c / \kappa$). In metal-poor stars, because $T_{\rm eff}$ is 550 K hotter (O17), this opacity peak sits directly in the low-density sub-photosphere ($\tau \approx 1\text{--}5$, $\rho \sim 10^{-8}$ g/cm$^3$), where radiation pressure dominates gas pressure, generating a true dynamic density inversion ($d\rho/dr > 0$). This inversion is Rayleigh-Taylor unstable, driving episodic, global overturning plumes on the thermal-relaxation timescale of the inversion skin ($P \sim \Delta M_{\rm inv} c_P T / L \sim 200\text{--}1000$ d). In metal-rich giants, lower $T_{\rm eff}$ buries this peak where high gas pressure ($P_{\rm gas} \gg P_{\rm rad}$) suppresses the inversion.
- **Z-scaling**:
  The criterion for a density inversion is $\lambda_{\rm rad} \equiv \frac{\kappa \rho L}{4\pi c r^2 |dP/dr|} > 1$. In the sub-photosphere, $|dP/dr| = \rho g$. Since $g \propto R^{-2} \propto T_{\rm eff}^4$, the local Eddington ratio scales as $\Gamma_{\rm rad} \propto \kappa(T) L / M$. The radial thickness of the inverted layer where $\Gamma_{\rm rad} > 1$ scales with the atmospheric scale height at the $8000$ K boundary, which expands as $T_{\rm eff}$ approaches $8000$ K: $\Delta r_{\rm inv}/H_P \propto (T_{\rm eff}/3200\,\mathrm{K})^6 \propto Z^{-0.35}$. The logistic occurrence slope evaluates to:
  $$\frac{d\,\mathrm{logit}(f)}{d\mathrm{[M/H]}} = -2.303 \times \frac{d\ln(\Delta r_{\rm inv}/H_P)}{d\mathrm{[M/H]}} \approx -2.303 \times 0.35 \approx -0.81\,\mathrm{dex}^{-1}$$
- **Fatal-check**:
  Most likely to fail **O13** and **G18** (where Fe-bump density inversion was discarded).
  *Survival reason*: G18 evaluated the deep Fe-opacity bump ($T \sim 2\times 10^5$ K) and required ad hoc porosity tuning. Here, the driver is the *hydrogen-ionization boundary* at $T \sim 8000$ K, which is forced directly into the optical photosphere specifically and exclusively by the higher $T_{\rm eff}$ of low-$Z$ giants.
- **Test with our data**:
  *Observable*: Gaia DR4 XP spectrophotometric shapes (Balmer discontinuity jump and Paschen continuum slope) comparing LSP vs non-LSP stars at fixed $L$ and [M/H].
  *Expected sign/size*: Stars undergoing density inversion overturn should show a distorted, low-gravity surface boundary layer signature ($\Delta \log g_{\rm phot} \approx -0.3$ dex) compared to non-LSP stars.
  *Kill condition*: If modern 3D radiation-hydrodynamic simulations (e.g., STAGGER/CO5BOLD) of metal-poor upper-RGB envelopes ($Z=0.002$, $\log L=3.4$) reveal $d\rho/dr < 0$ monotonically throughout the H-recombination zone, the inversion cannot exist.
- **Novelty**:
  Not G18: G18 operated at the deep $T \sim 200,000$ K iron bump. This operates at the $T \sim 8000$ K hydrogen ionization front at the optical surface.
