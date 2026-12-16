G1 Dust-driven floating shell — dead: wrong sign on upper RGB; shell cannot keep a stable clock; LSP dust is Z-independent (O5).
G2 Heated (non-dust) floating shell — dead: needs ~70,000 K; chaotic period; velocities 35-100 km/s vs 3.5 observed.
G3 Companion clock / companion + dusty cloud / eccentric companion time-in-dust — dead for >~90% (O6).
G4 Pulsation pacemaker / integer period ratios — dead (artefact).
G5 Chromospheric thermal-non-equilibrium cycle (molecular or H-recombination trigger, metal-line brake) — dead: pre-registered period-ratio test failed (O4).
G6 LSP = mass-loss pump — dead (globular clusters: LSP tracks [Fe/H], not mass-loss).
G7 Thin optically-thin upper "thermostat" layer (H-minus / metal-line cooling) — dead (O10).
G8 Fadeyev F/1O beat — dead (beat period hypersensitive to Z, contradicts O4; mostly non-Miras).
G9 Mode competition with radial pulsation — dead (O2: lighter stars have both stronger pulsation and more LSP; O7).
G10 Molecular (H2O / free-oxygen) cooling — dead (O9).
G11 Population/age mixture — dead (same rate in thin/thick disc/halo at fixed [M/H]).
G12 Convective vigour (bigger/more violent surface convection at low Z) measured by photocentre jitter — failed pre-registered test (O12). Caveat: jitter measures cell size not Mach number.
G13 Saio minimum-luminosity threshold shifting with Z — no support (O14); undecidable in our frozen-convection solver.
G14 Fe-opacity-bump damping (non-linear work saturation) — failed pre-registered test under frozen convection (O13).
G15 Hotter/smaller star at low Z ("size/Teff type") — grey (O15).
G16 Evolutionary-state mixture via missing metal-rich luminous RGB — minor at most (O16).
G17 Tachocline / core-envelope shear alpha-Omega dynamo (Gemini R0 H1) — untested; doubtful: needs differential rotation that red giants near the tip lack; claimed Alfven-time clock ~9 P is asserted, not derived.
G18 Sub-photospheric density inversion / porosity limit cycle (Gemini R0 H3) — untested; doubtful: claimed resonance tuning is ad hoc.
G19 H-burning shell thermal breathing (Gemini R0 H4) — untested; doubtful: shell thermal time >> LSP; fails carbon stars.
G20 Giant convective cell turnover / coherence filter (Gemini R0 H5) — overlaps G12.
G21 Acoustic-gravity cavity tunnelling from the core (Gemini R0 H6) — untested; doubtful: core g-cavity damping huge.
G22 Subharmonic parametric acoustic resonance / shock demultiplication (Gemini R0 H7) — violates O7 and the no-integer-ratio result.
G23 Convective Strouhal ratio tau_conv/P_puls resonance (Gemini critique) — untested; resembles G20/G12.
G24 Relative scale height H_p/R as control variable (Gemini critique) — untested; algebra had a sign fudge.
G25 (R1) TDC convective phase-lag driving of l=1 modes — KEPT as live candidate (it is the frozen-convection loophole); to be tested with a simplified TDC solver.
G26 (R1) Wind as acoustic energy leak that quenches LSP at high Z — near-dead: LSP stars are DUSTIER than non-LSP at fixed L (15 sigma) i.e. stronger wind goes WITH LSP; RGB mass loss is reported to DECREASE with Z (Li 2025); GCs keep rising to [Fe/H] -2.5.
G27 (R1) Small-scale dynamo quenching turbulent viscosity — untestable with our data (no Zeeman diagnostics); kept as grey.
G28 (R1) Envelope spin-up from core angular momentum crossing a Rossby threshold — to be tested if APOGEE line broadening is usable; doubtful (tip giants have v sin i ~1-3 km/s, tiny Omega tau).
G29 (R1-test, pre-registered P16) Convective VELOCITY version of G12: Gaia RV residual scatter after removing the periodic RV component is larger at low Z (non-LSP stars: -0.106 +/- 0.012 dex/dex, 9 sigma; caveat: RVS line strength also falls with Z, so RV errors rise) BUT adding it to the LSP logistic changes beta by 0.9% -> does NOT mediate. Dead as the explanation.
G30 (R2) Stochastically driven damped mode whose Q-factor (detectability) rises at low Z — KEPT as candidate; needs LSP linewidth/coherence vs Z (OGLE bulge light curves).
G31 (R2) H-minus electron-donor starvation thickening the superadiabatic layer (thermal relaxation mode) — partly tested already (P10: donors vs Fe indistinguishable; Mg-rich fewer LSP, O-rich more = consistent in sign, 2.5 sigma). Grey; no stronger test with our data.
G32 (R2) H2 latent-heat absorber at the outer boundary below Teff ~3350 K — to be tested (APOGEE Teff hinge).
G33 (R2) Molecular blanketing (TiO/H2O ~ Z) over-damps horizontal temperature anomalies; free carbon reverses it in C stars — to be tested if a blanketing index is available; overlaps G15/G32.
G34 (R2-test P18) H2 latent-heat cushion below Teff 3350 K — FAILED pre-registered test: hinge coefficient +0.30 +/- 0.42 (wrong sign), [Fe/H] slope unchanged; LSP fraction by Teff bin 0.46/0.42/0.47/0.49 (3200-3350/-3500/-3700/>3700 K) shows no drop.
G35 (R2-test P17) APOGEE VMACRO as turbulence proxy — UNUSABLE: in DR17 VMACRO for giants is an exact formula of [M/H] (R^2 = 1.000), and VSINI exists for 0.4% of our giants. So any hypothesis whose only test is APOGEE macroturbulence or v sin i is currently untestable for us.
G36 (R3) Envelope-mass starvation via larger degenerate core at low Z — dead by our own calibration: from O2, dlogit/dM ~ -1.7 per Msun; dMc/d[M/H] at fixed L ~ -0.02 Msun/dex -> beta ~ -0.04, 20x too small.
G37 (R3) Hydrogen-recombination-front exposure/impedance gate (Teff step ~3600 K) — to be tested (APOGEE Teff step + logg).
G38 (R3) Acoustic Reynolds-stress dipole circulation gated by turbulent viscosity — untestable with our data (needs real turbulence measure; see G35).
G39 (R3) Baroclinic m=1 thermal Rossby wave gated by molecular horizontal radiative smoothing — untestable (needs v sin i, see G35); also needs rotation that tip giants lack.
G40 (R3) H-ionisation-zone density inversion pushed into the photosphere in hotter low-Z giants — physically doubtful (H ionisation at ~1e4 K lies well below the photosphere for Teff 3200-3800 K); to be checked directly in our envelope models.
G41 (R3-test P19) Recombination-front exposure Teff step at 3600 K — FAILED pre-registered test: step +0.09 +/- 0.12, [Fe/H] slope shrinks only 11% with Teff step + logg.
G42 (R3 G40, model check) Sub-photospheric density inversion — our MLT envelopes DO have an inversion near the H-ionisation zone; its size (max outward density rise) is 0.25 at Z=0.002 vs 0.17 at Z=0.014 (logL 3.4, 1 Msun), grows with L, and is only slightly larger for 1.0 vs 1.5 Msun. If it were the single control variable, the Z effect calibrated on it would predict a mass effect ~7x weaker than the pulsation-mass result (O2) — so it cannot carry both O1 and O2 alone. Grey; physically it is just "low-Z stars are hotter" (G15) in another guise.
G43 (R4) Two-mode F/1O Hopf limit cycle (Reynolds-stress breathing) — a restatement of G8/G9 (mode beat / mode competition): beat period would be hypersensitive to Z (contradicts O4 flat period ratio) and no integer/phase locking was found (O7). Dead.
G44 (R4) Molecular opacity-contrast valve (H2O/C2H2 vs H-minus continuum; predicts strong positive [O/Fe] slope, C stars flip) — restatement of G10/G31/G33; the oxygen prediction already FAILED (P9: [O/Fe] does not raise LSP; P10: O is the worst predictor). Dead.
G45 (R4) Convective Mach ridge from the sign flip of dln(kappa)/dlnT near 3550 K — testable: the Teff coefficient of LSP occurrence should change sign across ~3550 K (pre-registered P20, APOGEE). See result line below.
G46 (R4) Mode-switch duty cycle (1O->F residence time ~ Z^-0.35) — needs clean sequence separation, which DR4 (no periods < 35 d, Wesenheit cannot separate) does not give; also a residence-time effect would shift the luminosity of the metal effect peak with Z. Untestable now; grey.
G47 (R4-test P20) Convective Mach ridge at 3550 K — FAILED pre-registered test: no peak (t_lo -0.05 +/- 0.10, t_hi +0.04 +/- 0.04, both wrong sign); LSP fraction by Teff bin 0.46/0.39/0.44/0.48/0.48/0.46/0.57 has a dip, not a ridge, near 3400 K.
G48 (R5) Gemini replied NO_MORE_IDEAS; least-dead = G25 (TDC phase lag) + G30 (Q-factor / coherence).
G49 (R6) Gemini replied NO_MORE_IDEAS a second time (final sweep with unconventional fields); least-dead again G25 (TDC).
G50 (R5-test P21) Q-factor/coherence G30 — GREY leaning dead: OGLE-III I-band, 506 SMC vs 2,467 LMC LSP stars matched in M_I, P, S/N: coherence R 1.004 vs 1.000 (diff +0.004 +/- 0.006), half-to-half phase drift 0.036 vs 0.036 cycles (diff -0.000 +/- 0.003). Phase drift is ~4x the noise floor (~0.01), so drift IS measured, but it does not differ between Z_SMC and Z_LMC (limit ~ +/-18% at 2 sigma).
G51 (P22, simplified local TDC, 96 models) — FAILED (wrong sign): dln(eta)/dlnZ = +0.07..+0.17 in all 32 (M,L,setting) combos; eta is set by R, L, M (rms 2%); mass and luminosity dependences and period ratio match observations, Z does not. Remaining loophole: non-local TDC / physics outside 1D structure.
G52 (Gemini web R1, NO_MORE_IDEAS; test P23) Harmonic phase (Courtney-Barrer+2026b) SMC vs LMC: secondary-minimum-type share 0.87 vs 0.82 (SMC-LMC +0.058 +/- 0.029, 2.0 sigma = grey, prereg support needed <=1 sigma); secondary-maximum (dipole) type 0.046 vs 0.059; harmonic detected 0.90 vs 0.80 (+0.10, 4 sigma: SMC LSPs less sinusoidal). Since >80% of ALL LSPs are 'secondary-minimum' type while companions are <10% (O6), Delta-phi ~ pi is not a clean binary marker.
G53 (Gemini web R2 '4 Hydrogen', NO_MORE_IDEAS again -> web loop closed). Accepted rebuttals: SMC/LMC Q test is weak; A2/A1 SMC 0.39 vs LMC 0.29 (6 sigma, exploratory); APOGEE [Fe/H]>-1: beta from small-amplitude LSPs ~0, large-amplitude -0.93 -> spectroscopic-bias vs real amplitude effect must be separated.
