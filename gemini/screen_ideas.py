"""Order-of-magnitude screening of Gemini's 10 mechanisms (M1-M10, gemini/logs/b_ideation.md).

Fiducial upper-RGB/early-AGB giant (the band -3.8 < M_RP < -2 that carries the metallicity
signal): M = 1.2 Msun, R = 150 Rsun, L = 2000 Lsun, Teff = 3500 K.
Observed: P_LSP ~ 400-600 d, P_LSP/P_puls(1O) ~ 9 independent of [M/H], RV amp ~3.5 km/s,
LSP phase jitter ~0.075 cycle, Delta T ~ 55 K.
Writes gemini/results/idea_screen.csv. Every number here is a rough (factor ~3) estimate.
"""
import csv, math, pathlib

G, c, sig, a_rad, kB, mH = 6.674e-8, 2.998e10, 5.670e-5, 7.566e-15, 1.381e-16, 1.673e-24
Msun, Rsun, Lsun, day = 1.989e33, 6.957e10, 3.828e33, 86400.0
M, R, L, Teff, mu = 1.2 * Msun, 150 * Rsun, 2000 * Lsun, 3500.0, 1.3
g = G * M / R**2
t_dyn = math.sqrt(R**3 / (G * M))
# first-overtone period via Q ~ 0.04 d (Trabucchi-like), fundamental ~ 2x
P_1O = 0.04 * math.sqrt((M / Msun) / (R / Rsun) ** 3) ** -1 * day
out = {}

def row(mid, quantity, value, note):
    out.setdefault(mid, []).append((quantity, value, note))

row("fid", "g [cm/s2]", g, "")
row("fid", "P_1O [d]", P_1O / day, "Q=0.04 d")
row("fid", "P_LSP expected = 9 P_1O [d]", 9 * P_1O / day, "")

# --- convective velocities (MLT, F ~ rho v^3) at representative envelope densities
for rho in (1e-9, 1e-8, 1e-7, 1e-6):
    vc = (L / (4 * math.pi * R**2 * rho)) ** (1 / 3) / 5.0  # /5: MLT efficiency factor
    row("conv", f"v_conv at rho={rho:g} [km/s]", vc / 1e5, "F=5 rho v^3")
# M4 megacell turnover with bulk-envelope v_conv (rho~1e-7)
vc_bulk = (L / (4 * math.pi * R**2 * 1e-7)) ** (1 / 3) / 5.0
row("M4", "P = 2R/v_conv(bulk) [d]", 2 * R / vc_bulk / day, "rho=1e-7; Stothers 2010 already proposed this")
row("M4", "P / P_1O", 2 * R / vc_bulk / P_1O, "observed ~9")
vc_top = (L / (4 * math.pi * R**2 * 1e-9)) ** (1 / 3) / 5.0
row("M4", "P = 2R/v_conv(near surface, rho=1e-9) [d]", 2 * R / vc_top / day, "ratio depends on which layer sets v_conv")
# radiative smoothing of a temperature fluctuation: thick vs thin regime
cp = 2.5 * kB / (mu * mH)
for kap, rho, lam in ((1e-3, 1e-10, 0.01 * R), (1e-3, 1e-9, 0.1 * R), (1e-2, 1e-7, R)):
    tau_lam = kap * rho * lam
    if tau_lam > 1:
        t_rad = 3 * rho**2 * cp * kap * lam**2 / (16 * sig * Teff**3)
        regime = "thick: t_rad grows with kappa (more metals = SLOWER smoothing)"
    else:
        t_rad = cp / (16 * kap * sig * Teff**3)
        regime = "thin: t_rad ~ 1/kappa (more metals = FASTER smoothing)"
    row("M4", f"t_rad kappa={kap},rho={rho:g},lam={lam/R:.1f}R [d] (tau={tau_lam:.2g})", t_rad / day, regime)

# --- M2/M9 rotation: angular-momentum conservation from MS
v_ms, R_ms = 2e5, 1.2 * Rsun  # 2 km/s MS (old low-mass star)
v_rg = v_ms * R_ms / R
row("M2", "v_rot if J conserved in envelope [km/s]", v_rg / 1e5, "observed vsini mostly <~1-2")
row("M2", "P_rot at v=1 km/s [yr]", 2 * math.pi * R / 1e5 / day / 365.25, "")
cs_phot = math.sqrt(5 / 3 * kB * Teff / (mu * mH))
row("M9", "c_s photosphere [km/s]", cs_phot / 1e5, "Gemini used 25 km/s")
for vr in (0.1e5, 1e5):
    row("M9", f"Rossby v_conv(bulk)/(2 v_rot) at v_rot={vr/1e5} km/s", vc_bulk / (2 * vr), "geostrophy needs <<1")
    row("M9", f"P = 4 pi v_rot R/c_s(phot)^2 at v_rot={vr/1e5} km/s [d]", 4 * math.pi * vr * R / cs_phot**2 / day, "P/P_puls proportional to v_rot -> ratio would scatter with rotation")
row("M9", "Gemini formula 4 pi v_rot R/c_s^2 with its own numbers [d]",
    4 * math.pi * 2e5 * R / (25e5) ** 2 / day, "Gemini wrote 480 d: extra x10 inserted")

# --- M3 g-modes near H shell
r_sh, M_core = 0.03 * Rsun, 0.45 * Msun
g_sh = G * M_core / r_sh**2
row("M3", "g at H shell [cm/s2]", g_sh, "Gemini used 1e4 at 0.05 R*")
row("M3", "N ~ sqrt(g/H) with H~0.01 Rsun [1/s]", math.sqrt(g_sh / (0.01 * Rsun)), "g-mode periods ~hours")

# --- M6 radiation pressure importance
for rho in (1e-10, 1e-9):
    row("M6", f"P_rad/P_gas at Teff, rho={rho:g}", (a_rad * Teff**4 / 3) / (rho * kB * Teff / (mu * mH)),
        "photosphere of a 3500 K giant has P_gas ~ g/kappa")
P_gas_phot = g / 1e-3
row("M6", "P_gas(photosphere) ~ g/kappa(1e-3) [dyn/cm2]", P_gas_phot, "")
row("M6", "P_rad/P_gas (photosphere)", (a_rad * Teff**4 / 3) / P_gas_phot, "<<1: not radiation dominated")

# --- M7 energy budget of the LSP light change
dE = 0.1 * L * 0.5 * 450 * day
row("M7", "Delta E per cycle for 10% L over half of 450 d [erg]", dE, "")
V = 4 * math.pi * R**2 * 2 * R
row("M7", "B needed to store it in 2R* shell [G]", math.sqrt(8 * math.pi * dE / V), "measured M-giant surface fields ~0.1-few G -> energy short by 1e3-1e4")

# --- M8 thermal valve
tau_th = 0.1 * Msun * 1e8 * 5e4 / L  # Gemini's own numbers (c_p*T per gram ~5e12)
row("M8", "tau_th (Gemini numbers) [d]", tau_th / day, "")
row("M8", "sqrt(t_dyn_puls*tau_th) / P_1O", math.sqrt(P_1O * tau_th) / P_1O, "observed 9; also tau_th/P scales ~L^-1.7 -> ratio not constant")

# --- M10 molecular levitation
kap_edd = 4 * math.pi * G * M * c / L
row("M10", "flux-mean kappa needed for Gamma=0.9 [cm2/g]", 0.9 * kap_edd, "gas-phase molecular kappa at 2000 K ~1e-3-1e-2")
row("M10", "Gemini ballistic 2v/g_eff (3.5 km/s, 0.15) [d]", 2 * 3.5e5 / 0.15 / day, "Gemini wrote 540 d: extra x10 inserted")

# --- M1 Alfven: equipartition field near surface and global crossing time
for rho in (1e-9, 1e-7):
    vc = (L / (4 * math.pi * R**2 * rho)) ** (1 / 3) / 5.0
    B = math.sqrt(4 * math.pi * rho) * vc
    row("M1", f"equipartition B at rho={rho:g} [G]", B, "v_A = v_conv by construction -> same clock as M4")

path = pathlib.Path(__file__).resolve().parent / "results" / "idea_screen.csv"
with open(path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["mechanism", "quantity", "value", "note"])
    for k, rows in out.items():
        for q, v, n in rows:
            w.writerow([k, q, f"{v:.3g}", n])
for k, rows in out.items():
    for q, v, n in rows:
        print(f"{k:5s} {q:70s} {v:10.3g}  {n}")
