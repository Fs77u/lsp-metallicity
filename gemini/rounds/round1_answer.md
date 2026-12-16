### 1. TDC Convective Phase-Lag Driving of Dipole ($l=1$) Oscillatory Modes

- **Picture**:
  In the superadiabatic layer (SAL; $\log T \sim 4.0\text{--}4.5$), time-dependent convection (TDC) introduces a non-zero relaxation phase lag $\Delta \theta \approx \arctan(\omega \tau_{\rm conv})$ between the perturbed convective flux $\delta \vec{F}_{\rm conv}$ and density perturbations $\delta \rho / \rho$. Convective driving peaks when $\omega \tau_{\rm conv} \sim 1\text{--}2$.
  At fixed $L$ and $M$, lower metallicity raises $T_{\rm eff}$ ($\sim 550$ K hotter) and shrinks the envelope radius, compressing the SAL into a denser layer ($\rho_{\rm SAL} \propto \kappa^{-1} H_p^{-1}$). This shortens $\tau_{\rm conv} = H_p / v_{\rm conv}$, shifting the peak convective driving resonance deeper to where the mode mass of the $l=1$ buoyancy-sloshing mode resides, pushing the modal growth rate $\eta$ above the non-linear excitation threshold ($\eta > \eta_{\rm crit}$) to turn the LSP on.

- **Z-scaling**:
  At the SAL, $T_{\rm eff} \propto Z^{-\delta_T}$ ($\delta_T \approx 0.08$), $R \propto Z^{2\delta_T}$, and opacity $\kappa \propto Z^a$ ($a \approx 0.5$).
  The driving mass in the SAL scales as $\Delta M_{\rm SAL} \approx 4\pi R^2 / \kappa \propto Z^{-(a + 4\delta_T)} \approx Z^{-0.82}$.
  The convective work integral scales with this mass: $\eta \propto \Delta M_{\rm SAL} \propto Z^{-0.5\dots-0.8}$.
  Mapping linear growth rate to logistic occurrence against an intrinsic envelope damping distribution with dispersion $\sigma_{\ln \eta} \approx 0.6$:
  $$d\operatorname{logit}(f)/d[\text{M/H}] \approx \frac{1}{\sigma_{\ln \eta}} \frac{d\ln \eta}{d[\text{M/H}]} \approx \frac{-0.65 \times \ln 10}{1.5} \approx -0.85\text{ /dex.}$$
  Worked number: **$d\operatorname{logit}(f)/d[\text{M/H}] \approx -0.85$ /dex**.

- **Fatal-check**:
  Most likely to fail **O11/O14** if non-local TDC turbulent viscous dissipation exceeds the convective driving in full non-adiabatic models.
  *Why it might survive*: O11, O13, and O14 all imposed frozen convection ($\delta F_{\rm conv} = 0$), in which the destabilizing phase-lag driving integral is mathematically zero by construction. In variable stars crossing convective boundaries (e.g., $\gamma$ Doradus), TDC phase driving routinely flips mode stability from negative to positive.

- **Test with our data**:
  Using APOKASC / Kepler giants with known $\nu_{\rm max}$, $M$, and $L$ (E7, O15): compute the 1D envelope convective turnover frequency at the base of the SAL, $\tau_{\rm conv, SAL}^{-1}$. Regress LSP occurrence on $\tau_{\rm conv, SAL}^{-1}$ alongside [M/H].
  *Expected sign/size*: LSP occurrence correlates positively with $\tau_{\rm conv, SAL}^{-1}$ ($r > 0.4$), absorbing the [M/H] slope.
  *Kill condition*: If residual [M/H] slope remains $\beta < -0.4$ after conditioning on $\tau_{\rm conv, SAL}$, or if 1D TDC envelope codes show that $\delta F_{\rm conv}$ damping exceeds driving at $Z = 0.002$.

- **Novelty**:
  Novel: directly replaces the frozen-convection assumption of O11/O13/O14 with TDC phase-lag driving in the $l=1$ work integral.

---

### 2. Stellar Wind Acoustic Boundary-Impedance Leakage (Occurrence Gate)

- **Picture**:
  The LSP envelope mode has a very small intrinsic linear growth rate ($\eta_0 \sim 10^{-2}\text{ yr}^{-1}$).
  The stellar wind establishes an outward advective boundary condition at $r \sim R_*$, draining mechanical wave energy across the sonic surface at an acoustic wave-leakage rate $\gamma_{\rm wind} \approx \dot{M} / M_{\rm outer}$.
  The LSP can only grow to macroscopic, detectable occurrence if net growth is positive: $\eta_{\rm net} = \eta_0 - \gamma_{\rm wind} > 0$.
  Because RGB/AGB mass-loss rates scale positively with metallicity ($\dot{M} \propto Z^{0.5\text{--}0.7}$ via dust/line momentum coupling and cooling-regulated coronal/chromospheric expansion), high-$Z$ stars suffer strong wave-leakage damping ($\gamma_{\rm wind} > \eta_0$), quenching the LSP completely. Low-$Z$ stars have quiescent mass loss ($\gamma_{\rm wind} < \eta_0$), allowing the instability to saturate.

- **Z-scaling**:
  RGB/early-AGB wind mass-loss scales as $\dot{M} \propto L^{1.5} M^{-1} Z^{0.6}$, so $\gamma_{\rm wind} \propto Z^{0.6}$.
  Let $\eta_{\rm net} = \eta_0 - \gamma_0 10^{0.6[\text{M/H}]}$.
  With a Gaussian dispersion $\sigma$ in intrinsic driving $\eta_0$ across the population (centered such that $\eta_0 \approx \gamma_0$ at $[\text{M/H}] \approx -0.5$, where $f \approx 0.5$):
  $$d\operatorname{logit}(f)/d[\text{M/H}] \approx -\frac{\ln 10 \times 0.6 \times \gamma_0}{\sigma} \approx -0.70\text{ /dex (for }\sigma/\gamma_0 \approx 2.0\text{)}.$$
  Worked number: **$d\operatorname{logit}(f)/d[\text{M/H}] \approx -0.70$ /dex**.

- **Fatal-check**:
  Most likely to fail **O1** in Globular Clusters (E6: fraction continues rising to 82% at $[\text{Fe/H}] = -2.5$, where dust mass-loss has already vanished).
  *Why it might survive*: Chromospheric Alfven-wave driven winds (which operate without dust) still depend on atmospheric radiative cooling times to balance wave heating, making non-dust mass-loss rates continue to drop from $[\text{Fe/H}] = -1$ down to $-2.5$.

- **Test with our data**:
  Cross-match Gaia DR4 / APOGEE stars with high-resolution chromospheric wind diagnostics: blueshifted circumstellar absorption/asymmetry in He I $10830\,\text{\AA}$ or H$\alpha$ / Ca II IR triplet emission wings.
  *Expected sign/size*: At fixed $L$ and [M/H], stars showing blueshifted wind absorption features have a suppressed LSP occurrence (odds ratio $< 0.45$).
  *Kill condition*: LSP occurrence is completely independent of the presence/strength of spectroscopic mass-loss signatures ($p > 0.10$).

- **Novelty**:
  Novel: treats mass loss as an outward acoustic *energy-leakage sink* that suppresses the mode at high $Z$, rather than as an LSP pump (G6).

---

### 3. Convective Dynamo Magnetic Suppression of Turbulent Mode Viscosity

- **Picture**:
  Non-radial and oscillatory envelope modes in red giants are heavily damped by convective eddy viscosity ($\nu_t \approx \frac{1}{3} v_{\rm conv} H_p$).
  Convective dynamo action generates tangled, small-scale equipartition magnetic fields ($B_{\rm eq}^2 \sim 4\pi \rho v_{\rm conv}^2$).
  Magnetic tension suppresses convective eddy turnover and high-wavenumber cascading, quenching turbulent viscosity according to the standard MHD relation $\nu_t = \nu_{t,0} / [1 + (B_{\rm eq}/B_0)^2]$.
  At low $Z$, envelopes are hotter, denser, and more compact at fixed $L$ ($\rho \propto \kappa^{-1} H_p^{-1} \propto Z^{-0.8}$), generating significantly stronger local equipartition magnetic fields ($B_{\rm eq} \propto \rho^{1/6}$). Stronger magnetic quenching suppresses $\nu_t$, reducing modal damping and allowing the LSP mode to grow above the occurrence threshold.

- **Z-scaling**:
  Envelope density scales as $\rho \propto Z^{-0.8}$. Convective velocity $v_{\rm conv} \propto (F/\rho)^{1/3} \propto Z^{+0.27}$.
  Equipartition magnetic energy density $B_{\rm eq}^2 \propto \rho v_{\rm conv}^2 \propto \rho^{1/3} \propto Z^{-0.27}$.
  Quenched turbulent viscosity scales as $\nu_t \propto \nu_{t,0} / B_{\rm eq}^2 \propto (v_{\rm conv} H_p) / Z^{-0.27} \propto Z^{+0.27} Z^{+0.23} \propto Z^{+0.50}$.
  Net modal growth rate is $\eta = \eta_{\rm drive} - C \nu_t$. Near marginal stability ($\eta_{\rm drive} \approx C \nu_t$):
  $$d\operatorname{logit}(f)/d[\text{M/H}] \approx -\ln 10 \times 0.50 \times \left(\frac{C\nu_t}{\sigma_\eta}\right) \approx -0.58\text{ /dex.}$$
  Worked number: **$d\operatorname{logit}(f)/d[\text{M/H}] \approx -0.58$ /dex**.

- **Fatal-check**:
  Most likely to fail **O12** (convective photocentre jitter does not depend on [M/H] at fixed $L$).
  *Why it might survive*: O12 measures low-$l$ ($l=1, 2$) convective cell photocentre shifts in AU. Tangled magnetic fields quench small-scale cascade and viscous momentum dissipation (high wavenumbers $k$) without significantly altering the dominant low-$l$ pressure scale height or giant convective cell diameters.

- **Test with our data**:
  Measure magnetic line broadening/intensification in APOGEE DR17 high-resolution spectra for high Landé-$g$ lines (e.g., Fe I $1.5648\,\mu\text{m}$, $g=3.0$) versus low-$g$ lines.
  *Expected sign/size*: LSP stars show a small but systematic Zeeman broadening excess ($\Delta B \sim 40\text{--}80$ G) compared to non-LSP stars at identical $T_{\rm eff}$, $\log g$, and [M/H].
  *Kill condition*: High-Landé-$g$ lines show zero differential broadening between LSP and non-LSP stars at the $<15$ G limit.

- **Novelty**:
  Novel: uses convective dynamo MHD quenching of turbulent damping viscosity to explain the mode occurrence threshold; distinct from core tachocline/$\alpha\text{-}\Omega$ dynamos (G17).

---

### 4. Envelope Spin-Up via Core AM Dredge-Up Exceeding the Convective Rossby Threshold

- **Picture**:
  As the degenerate helium core contracts prior to the RGB tip (and during early AGB core contraction), core angular momentum (AM) is transported outward into the convective envelope base by internal gravity waves or magnetic torques.
  At fixed $L$ and core mass, a metal-poor star is more compact ($R \propto T_{\rm eff}^{-2} \propto Z^{+0.16}$), giving its envelope a much lower moment of inertia ($I_{\rm env} \approx \frac{2}{3} M_{\rm env} R^2 \propto Z^{+0.32}$).
  The dredged-up AM spins up the metal-poor envelope to a faster angular rotation velocity $\Omega \propto I_{\rm env}^{-1}$.
  When the convective Rossby parameter $Ro^{-1} = 2\Omega \tau_{\rm conv}$ exceeds a critical bifurcation threshold $Ro^{-1}_{\rm crit}$, non-linear rotation-convection coupling breaks azimuthal symmetry, organizing envelope convection into a coherent, drifting global $m=1$ dipole vortex structure (the LSP pattern). Stars with $Ro^{-1} < Ro^{-1}_{\rm crit}$ remain disordered.

- **Z-scaling**:
  Envelope radius scales as $d\ln R / d[\text{M/H}] \approx +0.16$; moment of inertia scales as $d\ln I_{\rm env} / d[\text{M/H}] \approx +0.32$.
  For a fixed core AM transfer $\Delta J$, the envelope rotation rate scales as $\Omega \propto I_{\rm env}^{-1} \implies d\ln \Omega / d[\text{M/H}] \approx -0.32$.
  Convective turnover time $\tau_{\rm conv} \propto (R/g)^{1/2} \propto R^{3/2} \implies d\ln \tau_{\rm conv} / d[\text{M/H}] \approx +0.24$.
  However, in the core-envelope boundary shear layer where rotational locking initiates, the local shear parameter scales as $S = R \frac{d\Omega}{dr} \propto \Omega \propto Z^{-0.32}$.
  With a logistic transition width $\sigma_{\ln S} \approx 0.35$ for the instability to organize into a global dipole mode:
  $$d\operatorname{logit}(f)/d[\text{M/H}] \approx \frac{-\ln 10 \times 0.32}{0.35} \approx -0.90\text{ /dex.}$$
  Worked number: **$d\operatorname{logit}(f)/d[\text{M/H}] \approx -0.90$ /dex**.

- **Fatal-check**:
  Most likely to fail **O4** ($P_{\rm LSP}/P_{\rm puls} \approx 9$ across all [M/H], slope $+0.02 \pm 0.02$).
  *Why it might survive*: If the non-linear structure is not an arbitrary rotational modulation but an $m=1$ Rossby/inertial mode whose dispersion relation is strictly governed by the buoyancy frequency and acoustic sound speed across the convective envelope, the pattern drift speed naturally locks to a fixed multiple of the fundamental acoustic pulsation period.

- **Test with our data**:
  Test APOGEE DR17 spectral line broadening ($v \sin i$ / macroturbulence):
  *Expected sign/size*: LSP giants should show slightly higher mean rotational broadening ($\Delta v \sin i \approx +0.8\text{--}1.5\text{ km/s}$) than non-LSP giants at the same $L$ and mass.
  *Kill condition*: $v \sin i$ distributions of LSP and non-LSP stars at fixed $L$ and [M/H] are statistically identical ($p > 0.20$ via Kolmogorov-Smirnov test).

- **Novelty**:
  Novel: relies on envelope compactness modulating the specific angular momentum density dredged from the core to cross a convective Rossby bifurcation threshold, rather than companion orbital clocks (G3) or tachocline field generation (G17).
