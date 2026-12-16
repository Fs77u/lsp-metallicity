### 1. Convective Noise-Excited Damped Mode with $Q$-Factor Detectability Threshold

- **Picture**: The LSP is not an overstable limit cycle, but a stable, damped global envelope mode stochastically driven by turbulent convective noise. Gaia DR4 flags an LSP only when the mode's Fourier peak is coherent enough to emerge above the granulation red-noise floor ($Q = \omega / 2\gamma > Q_{\mathrm{crit}} \approx 5\text{--}10$). Radiative damping $\gamma$ in the subphotosphere scales with opacity $\kappa \propto Z^{0.7}$; lower metallicity reduces damping, boosting $Q$ and making the peak detectable even when mode energy is small.
- **Z-scaling**: Radiative damping rate $\gamma \propto \kappa_{\mathrm{Ross}} \propto Z^{0.70}$, giving quality factor $Q = \omega / (2\gamma) \propto Z^{-0.70}$. In Lomb-Scargle periodograms, peak power over background noise scales as $\mathrm{SNR} \propto Q$. Assuming a log-normal distribution of turbulent driving power with dispersion $\sigma_{\ln \mathrm{SNR}} \approx 1.6$:
$$\frac{d\,\mathrm{logit}(f)}{d[\mathrm{M/H}]} = \frac{d\ln Q / d[\mathrm{M/H}]}{\sigma_{\ln \mathrm{SNR}}} = \frac{-0.70 \times \ln 10}{1.6} = -1.01\,\mathrm{dex}^{-1}$$
- **Fatal-check**: **O3** (at fixed mass in Bulge/MCs, metal-poor stars have *smaller* amplitudes). 
  *Why it survives*: For a stochastically driven mode, root-mean-square amplitude scales as $A_{\mathrm{rms}} \propto \sqrt{\mathcal{P}_{\mathrm{turb}}/\gamma}$. If convective driving power $\mathcal{P}_{\mathrm{turb}}$ drops faster with lower $Z$ (e.g., lower convective Mach number in hotter envelopes) than damping $\gamma$, $A_{\mathrm{rms}}$ decreases while peak sharpness $Q \propto 1/\gamma$ increases. Metal-poor stars therefore produce smaller amplitudes that are nonetheless more easily extracted as single periodic signals.
- **Test with our data**: High-cadence Kepler/APOKASC and OGLE-III light curves. Fit the LSP power spectrum with a Lorentzian to measure the damping linewidth $\Gamma = \gamma / \pi$. 
  *Expected*: Linewidth broadens with metallicity: $d\ln \Gamma / d[\mathrm{M/H}] \approx +0.7$. 
  *Kill condition*: Linewidth $\Gamma$ is independent of $[\mathrm{M/H}]$, or LSPs exhibit strict limit-cycle phase coherence ($Q \to \infty$).
- **Novelty**: G12 tested spatial cell size (photocentre jitter); this is temporal damping/filtering of a driven cavity.

---

### 2. $H^-$ Electron-Donor Starvation and Superadiabatic Layer Expansion

- **Picture**: At $T < 5000\text{ K}$, envelope opacity is governed by $H^-$, requiring free electrons from low-ionization metals (Fe, Mg, Si; IP $\sim 7.5\text{--}8.0\text{ eV}$). At $[\mathrm{M/H}] < -0.4$, electron donors are exhausted; $\kappa_{H^-}$ drops by up to an order of magnitude, slashing convective efficiency ($\Gamma_{\mathrm{conv}} \propto \kappa$) and expanding the superadiabatic layer from a thin skin into a deep zone ($\Delta R / R \sim 0.15\text{--}0.25$). The thermal relaxation time of this expanded layer, $\tau_{\mathrm{th}} = \int c_v \rho T dr / L$, grows to $200\text{--}1000\text{ d}$, triggering an oscillatory thermal relaxation mode (the LSP).
- **Z-scaling**: Layer mass $M_{\mathrm{super}} \propto \kappa^{-1} \propto n_e^{-1} \propto Z_{\mathrm{donor}}^{-1}$. The thermal timescale $\tau_{\mathrm{th}} \propto M_{\mathrm{super}} \propto Z^{-1}$. Occurrence requires $\tau_{\mathrm{th}}$ to fall within the dynamic envelope resonance window ($\tau_{\mathrm{th}} \sim 9 P_{\mathrm{puls}}$). Parameterising the matching window as a logistic activation with width $\sigma_{\ln \tau} \approx 2.5$:
$$\frac{d\,\mathrm{logit}(f)}{d[\mathrm{M/H}]} = \frac{d\ln \tau_{\mathrm{th}} / d[\mathrm{M/H}]}{\sigma_{\ln \tau}} = \frac{-1.0 \times \ln 10}{2.5} = -0.92\,\mathrm{dex}^{-1}$$
- **Fatal-check**: **O9** (APOGEE: more [O/Fe] gives more LSPs, but more [Mg/Fe] gives fewer). 
  *Why it survives*: It predicts this dichotomy. Mg (IP = 7.65 eV) and Fe (IP = 7.90 eV) are primary electron donors; adding [Mg/Fe] increases $n_e$, raising opacity and thinning the superadiabatic layer (quenching LSPs). Oxygen (IP = 13.62 eV) donates zero electrons at these temperatures, leaving electron starvation intact while shifting the molecular balance.
- **Test with our data**: In APOGEE DR17, perform logistic regression using individual electron-donor abundances (Mg, Si, Al, Fe) versus non-donors (O, C, N). 
  *Expected*: Donors show significant negative coefficients ($\beta_{\mathrm{Mg,Fe}} < 0$), while non-donors show $\beta \approx 0$ or positive. 
  *Kill condition*: Stars with depleted [Mg/Fe] at fixed [Fe/H] show equal or lower LSP occurrence than Mg-rich stars.
- **Novelty**: Identifies free electron supply as the physical trigger for superadiabatic envelope restructuring; distinct from thin-crust radiative cooling (G7, G10).

---

### 3. $H_2$ Molecular Latent-Heat Wave Absorber

- **Picture**: In metal-rich red giants ($T_{\mathrm{eff}} \sim 3000\text{--}3200\text{ K}$), molecular hydrogen ($H_2$) forms in the outermost scale heights. The large dissociation energy of $H_2$ (4.48 eV) acts as a thermodynamic latent-heat sponge ($\Gamma_1 \to 1.1$, $c_v$ spikes), absorbing mechanical work and damping long-period standing waves at the boundary. At lower $[\mathrm{M/H}]$, giants at fixed $L$ are $\sim 550\text{ K}$ hotter ($T_{\mathrm{eff}} \approx 3600\text{--}3800\text{ K}$); the entire photosphere stays above the $H_2$ dissociation threshold ($T \gg 3200\text{ K}$), removing the absorbing cushion and establishing a reflective outer boundary that allows the 9x mode to resonate.
- **Z-scaling**: The outer $H_2$ mass fraction follows Saha dissociation: $y_{H2} \propto P_{\mathrm{phot}} \exp(D_{H2}/k T_{\mathrm{eff}})$. With $T_{\mathrm{eff}} \propto Z^{-0.06}$ at fixed $L$, $\Delta T_{\mathrm{eff}} / T_{\mathrm{eff}} \approx -0.06 \ln 10\,[\mathrm{M/H}] \approx -0.138\,[\mathrm{M/H}]$. The exponential factor shifts by $\Delta (D_{H2}/k T) \approx \frac{52,000}{3200} \times (0.138\,[\mathrm{M/H}]) \approx 2.24\,[\mathrm{M/H}]$. Mode quenching occurs when wave absorption optical depth $\tau_{\mathrm{abs}} \propto y_{H2} > 1$. With envelope transition width $\sigma_{\mathrm{env}} \approx 2.8$:
$$\frac{d\,\mathrm{logit}(f)}{d[\mathrm{M/H}]} \approx \frac{-2.24}{2.8} = -0.80\,\mathrm{dex}^{-1}$$
- **Fatal-check**: **O15** (APOGEE: $T_{\mathrm{eff}}$ slope is positive at low $Z$, negative at high $Z$). 
  *Why it survives*: The $H_2$ cushion is an on/off threshold. At high metallicity ($T_{\mathrm{eff}} \lesssim 3300\text{ K}$), cooling the star increases $H_2$ and quenches the mode. At low metallicity ($T_{\mathrm{eff}} > 3500\text{ K}$), $H_2$ is fully dissociated ($y_{H2} \to 0$); the absorber is permanently absent, allowing ordinary thermal driving to dominate with the opposite temperature dependence.
- **Test with our data**: High-resolution APOGEE/CRIRES spectra tracking the $H_2$ 1-0 S(1) quadrupole line or deep CO band-head depths (probing boundary temperatures below 3200 K). 
  *Expected*: LSP occurrence drops sharply to zero below $T_{\mathrm{eff}} \approx 3350\text{ K}$ independent of $[\mathrm{M/H}]$. 
  *Kill condition*: Confirmed high LSP occurrence in stars with strong photospheric $H_2$ molecular absorption.
- **Novelty**: Operates via equation-of-state latent heat buffering ($\Gamma_1 \approx 1.1$), not molecular line radiative cooling (G10).

---

### 4. Endogenous Free-Carbon Inversion of Molecular Blanketing

- **Picture**: Global horizontal temperature anomalies driving LSPs are over-damped if high molecular line blanketing forces the outer boundary into a steep, low-density radiative equilibrium. In oxygen-rich giants, molecular blanketing ($TiO, H_2O$) scales with initial metal abundance ($O_{\mathrm{free}} \propto Z_{\mathrm{init}}$), so low $[\mathrm{M/H}]$ strips the blanket and permits LSPs. In carbon stars, carbon is injected by Third Dredge-Up ($\Delta C_{\mathrm{TDU}}$); excess free carbon is $C_{\mathrm{free}} = \Delta C_{\mathrm{TDU}} - O_{\mathrm{init}}$. Lower initial $Z_{\mathrm{init}}$ leaves *less* oxygen to lock carbon into CO, producing *more* free carbon, which increases carbon molecular opacity ($C_2, C_3, CN$) and quenches LSPs at low $Z$.
- **Z-scaling**: In O-rich stars, molecular optical depth $\tau_{\mathrm{mol}} \propto Z_{\mathrm{init}}^{0.8}$. In C-stars, $C_{\mathrm{free}} = \Delta C_{\mathrm{TDU}} - \alpha Z_{\mathrm{init}}$, yielding an inverted dependence $\tau_{\mathrm{mol, C}} \propto Z_{\mathrm{init}}^{-0.6}$. Mapping the suppression through a threshold $\mathrm{logit}(f) \propto -\ln \tau_{\mathrm{mol}}$:
  * O-rich stars: 
    $$\frac{d\,\mathrm{logit}(f)}{d[\mathrm{M/H}]} = -0.8 \times \ln 10 \approx -0.84\,\mathrm{dex}^{-1}$$
  * Carbon stars: 
    $$\frac{d\,\mathrm{logit}(f)}{d[\mathrm{M/H}]} = +0.6 \times \ln 10 \approx +0.62\,\mathrm{dex}^{-1}$$
- **Fatal-check**: **O1** (strongest occurrence is just below/at the RGB tip, before TDU occurs). 
  *Why it survives*: On the RGB, there is no TDU, so blanketing is set entirely by initial $Z$ (O-rich regime holds cleanly). On the TP-AGB, TDU occurs, producing the observed sign flip between O-rich and C-rich stars (**O8: LMC 55% $\to$ SMC 43%**) precisely where carbon stars exist.
- **Test with our data**: OGLE-III Magellanic Cloud AGB sample combined with 2MASS/Spitzer colours. Evaluate LSP fraction against the photometric $C/O$ index across the transition from $C/O < 1$ to $C/O > 1$. 
  *Expected*: LSP fraction peaks near $C/O \approx 1.0$ (where both free O and free C are locked in CO, minimising molecular blanketing) and falls off towards both lower $C/O$ (high-$Z$ O-rich) and higher $C/O$ (low-$Z$ C-rich). 
  *Kill condition*: In carbon stars, LSP occurrence does not correlate negatively with excess free carbon $(C - O)$.
- **Novelty**: Not in graveyard; introduces nucleosynthetic CO-scavenging to reconcile the opposite metallicity trends of O-rich and C-rich stars.
