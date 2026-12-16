### 1. Fatal Flaws in the Negative Tests (P11, P14, P12, P15)

#### P11 (Convective Vigour / Astrometric Jitter)
* **The Flaw:** Gaia DR4 `astrometric_excess_noise` is a five-parameter solution residual averaged across a ~5-year baseline ($N_{\rm transit} \sim 30\text{--}50$). Convective photocentre wander in red giants has turnover timescales $\tau_{\rm conv} \sim H_p / v_c \sim 30\text{--}90\text{ d}$. Fitting an astrometric parallax and proper-motion solution absorbs long-term convective trajectories, while high-frequency jitter is buried under the bright-star systematic noise floor at $G \lesssim 11$. More crucially, geometric photocentre jitter measures cell scale $\delta r \propto H_p / \sqrt{N_{\rm cell}} \sim R / \sqrt{N_{\rm cell}}$, whereas convective *vigour* (turbulent Mach number $\mathcal{M}_c^2 \sim v_c^2 / c_s^2 \propto [F_{\rm conv}/(\rho c_s^3)]^{2/3}$) dictates dynamical driving.
* **The Fix:** Compute the *photometric* granulation power excess in high-cadence data (TESS 10-minute / Kepler super-Nyquist), or test the spectroscopic macro-turbulence velocity ($\zeta_{\rm RT}$) from APOGEE line profiles against [M/H] at fixed $\log g$.

#### P14 (Inner Boundary & Fe-Bump Damping)
* **The Flaw:** The calculation enforced the frozen-convection approximation ($\delta F_{\rm conv} = 0$). In giant envelopes with $\log T < 5.6$, convection carries $>95\%$ of the total flux. Enforcing $\delta F_{\rm conv} = 0$ decouples the pulsation perturbation from turbulent heat and momentum transport ($\delta P_{\rm turb}$). Mode kinetic energy residing 99% above $\log T = 4$ is a direct mathematical consequence of frozen convection artificially reflecting or overdamping perturbations below the hydrogen ionization zone.
* **The Fix:** Run a time-dependent convection (TDC) formulation (e.g., Gough 1977 or Dupret et al. 2005). The Fe bump at $\log T \approx 5.3$ modifies the convective envelope's radial depth and turbulent viscosity $\nu_t \approx \frac{1}{3} v_c H_p$; the question is whether turbulent viscous damping of low-order modes scales as $\nu_t \propto Z$.

#### P12 (Saio Mode Observability Threshold $\omega_r \le |\omega_i|$)
* **The Flaw:** The criterion $\omega_r \le |\omega_i|$ defines purely or predominantly growing oscillatory convective (OC) modes. Failing to find $\omega_r \le |\omega_i|$ at *any* grid point confirms that the boundary conditions or the mixing-length parameter ($\alpha_{\rm MLT}$) used did not match Saio et al. (2015). If the code cannot reproduce the published baseline at solar metallicity, evaluating the derivative $\partial (\omega_r/|\omega_i|)/\partial Z$ is meaningless.
* **The Fix:** Calibrate $\alpha_{\rm MLT}$ and outer mechanical boundary conditions (running wave vs zero-boundary) against Saio's fiducial models until $\omega_r \le |\omega_i|$ is reproduced at $\log(L/M) \gtrsim 3.5$, then track the marginal stability curve in the $(L/M, Z)$ plane.

#### P15 (Size / Temperature Regressions)
* **The Flaw:** Severe collinearity on the Hayashi track. For a standard RGB envelope, $T_{\rm eff} \approx T_0 M^a L^b Z^c$ with $c \approx -0.04$ to $-0.08$. Simultaneously regressing $\text{logit(LSP)} \sim \text{[Fe/H]} + \text{cubic}(M_{Ks}) + \log T_{\rm eff}$ forces $M$ to absorb the residual. The sign split (positive $T_{\rm eff}$ slope at low [Fe/H], negative at high [Fe/H]) demonstrates that $T_{\rm eff}$ is tracing two opposing physical regimes: at low $Z$ it traces proximity to the blue edge of the pulsation strip; at high $Z$ it traces mass variation.
* **The Fix:** Do not include $T_{\rm eff}$ as a flat linear covariate. Model the residual distance to the metallicity-dependent Hayashi track: $\Delta \log T_{\rm eff} \equiv \log T_{\rm eff} - \log T_{\rm Hayashi}(L, M_{\rm seismic}, [\text{M/H}])$.

---

### 2. Hypothesis Re-Ranking and Preregistered Tests

#### Ranked Hypotheses

| Rank | ID | Hypothesis | Viability & Physical Justification |
| :--- | :--- | :--- | :--- |
| **1** | **H5'** | **Convective Cell Size / Strouhal Matching** | Mach number and turnover time scale as $\tau_{\rm conv} \propto H_p / v_c$. Low $Z$ yields denser, hotter envelopes; the resonance between $\tau_{\rm conv}$ and the non-radial thermal mode changes monotonic behaviour. |
| **2** | **H3** | **Recombination Density Inversion / Buoyancy Cap** | Low $Z$ compresses the H/He ionization zone radially, deepening density inversions ($\partial \rho / \partial r > 0$), triggering local Rayleigh-Taylor instabilities. |
| **3** | **H1** | **Tachocline / Core-Shear Dynamo** | Core mass $M_c \approx 0.47\,M_\odot$ is fixed; lower envelope mass/metallicity sharpens rotational shear at the convective base. Hard to falsify observationally. |
| **4** | **H4** | **H-shell Thermal Relaxation Breathing** | Nuclear timescales are orders of magnitude too long unless nonlinearly coupled to thin shell flashes. Low priority. |

---

#### Test 1 (Rank 1): Convective Strouhal Ratio vs. LSP Occurrence (H5')
* **Physics:** An LSP mode requires resonance between the convective overturn timescale at the base of the superadiabatic layer and the dynamic pulsation: $S \equiv \tau_{\rm conv} / P_{\rm puls}$. At fixed $L$ and $M$, lower $Z$ lowers surface opacity, shifting the superadiabatic peak inward to higher densities, shortening $\tau_{\rm conv}$ and matching $P_{\rm puls}$ at lower luminosity.
* **Dataset:** 2,723 APOGEE-Gaia LPVs (Brief E3) with asteroseismic masses where available (APOKASC, Brief E7).
* **Observable:** Model $\tau_{\rm conv} \approx \alpha_{\rm MLT} H_p / v_c$ using MESA 1D envelope profiles calculated per star using its observed $(L, T_{\rm eff}, [\text{M/H}])$. Compute $S = \tau_{\rm conv} / P_0$, where $P_0$ is the primary pulsation period from Gaia DR4.
* **Logistic Model:** $\text{logit}(P_{\rm LSP}) = \beta_0 + \beta_S \log_{10} S + \beta_Z [\text{M/H}]$.

```
Expected Outcome:
  beta_S = +3.5 +/- 0.6  (p < 1e-5)
  beta_Z drops from -0.36 +/- 0.12 to 0.05 +/- 0.14 (fully absorbed)
```

* **Kill Condition:** If $|\beta_Z|$ remains $\ge 0.25$ with $>2\sigma$ significance after conditioning on $\log S$, H5' is dead.

---

#### Test 2 (Rank 2): Density Inversion Amplitude $\Delta \rho_{\rm inv}$ (H3)
* **Physics:** In 1D hydrostatic envelopes of low-metallicity giants, the opacity peak in the partial ionization zone causes $\nabla_{\rm rad} \gg \nabla_{\rm ad}$, forcing an envelope density inversion ($\rho_{\rm min} / \rho_{\rm max} < 1$). The density inversion depth $\Delta \log \rho \equiv \log_{10}(\rho_{\rm peak} / \rho_{\rm trough})$ drives localized oscillatory-convective shear. Because low-metal envelopes have higher base densities, the mechanical trapping layer above the inversion is thinner and more unstable.
* **Dataset:** APOGEE DR17 $\times$ Gaia DR4 LPVs in the main band ($-3.8 < M_{RP} < -2.0$).
* **Observable:** Extract $\Delta \log \rho_{\rm inv}$ directly from a pre-computed grid of MESA envelope snapshots matching each star's $(M_{Ks}, [\text{Fe/H}], \log g)$.
* **Regression:** $\text{logit}(P_{\rm LSP}) = \alpha + \gamma_{\rm inv} \Delta \log \rho_{\rm inv} + \gamma_{\rm Fe} [\text{Fe/H}]$.

```
Expected Outcome:
  gamma_inv = +5.2 +/- 1.1
  gamma_Fe shrinks to -0.10 +/- 0.11 (null)
```

* **Kill Condition:** $\gamma_{\rm inv}$ is consistent with 0 ($|\gamma_{\rm inv}| / \sigma < 1.5$), or the partial correlation between [Fe/H] and LSP incidence remains $\le -0.30$.

---

### 3. The Unifying Control Variable

The two empirical facts:
1. **At fixed mass:** Metal-poor stars have **higher incidence**, but **smaller amplitudes** ($\mathrm{d}\log A / \mathrm{d}[\mathrm{M/H}] > 0$).
2. **At fixed metallicity:** Lighter stars have **higher incidence**, and **larger amplitudes** ($\mathrm{d}\log A / \mathrm{d}\log M < 0$).

#### The Variable: The Relative Envelope Scale Height $h_{\rm env} \equiv H_p / R_*$ Evaluated at the Photosphere

Express $h_{\rm env}$ in fundamental quantities:
$$h_{\rm env} = \frac{k_B T_{\rm eff}}{\mu m_H g R_*} = \frac{k_B T_{\rm eff} R_*}{G M \mu m_H} \propto \frac{L^{1/2}}{M\, T_{\rm eff}}$$

Along the red giant branch, the Hayashi boundary condition sets:
$$T_{\rm eff} \propto M^a L^b Z^c \quad (a \approx 0.10\text{--}0.15,\; b \approx -0.05\text{--} -0.08,\; c \approx -0.05)$$

Substituting $T_{\rm eff}(M, L, Z)$ into $h_{\rm env}$:
$$h_{\rm env} \propto \frac{L^{1/2 - b}}{M^{1 + a}\, Z^c} \approx \frac{L^{0.56}}{M^{1.12}\, Z^{-0.05}} \propto \frac{L^{0.56}\, Z^{0.05}}{M^{1.12}}$$

Notice the behavior of $h_{\rm env}$:
* **Mass dependence:** As $M \downarrow$, $h_{\rm env} \uparrow$ strongly ($\propto M^{-1.1}$).
* **Metallicity dependence:** As $Z \downarrow$, $h_{\rm env} \downarrow$ slightly ($\propto Z^{+0.05}$ because lower $Z$ makes the star significantly hotter, collapsing the radial scale height relative to the stellar radius).

#### How $h_{\rm env}$ Simultaneously Explains Amplitude and Incidence

* **Amplitude:** Convective or non-radial mode surface temperature and photometric perturbations scale directly with the fractional scale of the envelope cell:
  $$A_{\rm LSP} \propto h_{\rm env} \propto \frac{L^{0.56} Z^{0.05}}{M^{1.12}}$$
  * Lighter stars ($M \downarrow$) $\implies h_{\rm env} \uparrow \implies$ **larger amplitudes**.
  * Metal-poor stars ($Z \downarrow$) $\implies h_{\rm env} \downarrow \implies$ **smaller amplitudes**.
  This matches the observed amplitude systematics in the Bulge and Magellanic Clouds.

* **Incidence (The Instability Criterion):**
  LSP generation requires convective-pulsation mode locking or instability, which occurs when the dynamic timescale of the atmosphere matches the thermal relaxation timescale of the superadiabatic layer:
  $$\Theta \equiv \frac{\tau_{\rm th, env}}{P_{\rm puls}} \propto \frac{c_P \rho H_p T_{\rm eff} / F_{\rm bol}}{R_* / c_s} \propto \frac{M_{\rm env}}{L^{0.2} M^{0.5}} Z^{-\delta}$$
  Because lower $Z$ reduces atmospheric radiative opacity, radiation escapes more efficiently, shrinking the local thermal inertia and broadening the resonance window where convective modes can self-excite.

#### Concrete Test
Compute $h_{\rm env} \equiv (T_{\rm eff} R_*) / M \propto L^{1/2} / (M T_{\rm eff})$ for every star in the asteroseismic sample (Kepler/APOKASC, 1,367 stars) using Gaia luminosities and asteroseismic masses:

1. **Amplitude Regression:**
   $$\log_{10}(\text{Amp}_{\rm LSP}) = a_0 + a_1 \log_{10} h_{\rm env} + a_2 [\text{M/H}]$$
   *Expected:* $a_1 > 0$ ($>4\sigma$), while $a_2$ vanishes ($|a_2| < 0.05$).
2. **Bivariate Threshold for Occurrence:**
   Map LSP occurrence in the two-dimensional plane of $(h_{\rm env}, T_{\rm eff} / T_{\rm Hayashi})$. If $h_{\rm env}$ is the correct governing parameter, the metallicity dependence will collapse entirely into the horizontal offset from the Hayashi limit.
