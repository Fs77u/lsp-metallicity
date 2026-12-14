"""Answer to Gemini critique Part 2.1 ("metals INSULATE, so radiative loss falls with Z").

Spiegel (1957) Newtonian cooling rate of a temperature fluctuation of wavenumber k in a gray
medium of absorption coefficient chi = kappa*rho:
    1/t = (16 kappa sigma T^3 / c_p) * [1 - (chi/k) * arccot(chi/k)]
Thin limit (chi << k): 1/t ~ kappa  -> more metals = faster loss.
Thick limit (chi >> k): 1/t ~ 1/kappa -> more metals = slower loss (Gemini's argument).
We print d ln(1/t) / d ln kappa versus the optical thickness of one wavelength, tau_lambda = chi*2pi/k.
Writes gemini/results/radiative_damping.csv.
"""
import csv, math, pathlib
sig, T, cp = 5.670e-5, 3500.0, 1.6e8

def rate(kappa, rho, k):
    x = kappa * rho / k
    return 16 * kappa * sig * T**3 / cp * (1 - x * (math.pi / 2 - math.atan(x)))

rows = []
rho, k = 1e-9, 2 * math.pi / 1e12  # lambda = 1e12 cm ~ 0.1 R*
for lk in [x / 4 for x in range(-24, 9)]:
    kap = 10**lk
    r1, r2 = rate(kap, rho, k), rate(kap * 1.01, rho, k)
    tau_lam = kap * rho * 1e12
    rows.append((tau_lam, kap, 1 / r1 / 86400, math.log(r2 / r1) / math.log(1.01)))
out = pathlib.Path(__file__).resolve().parent / "results" / "radiative_damping.csv"
with open(out, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["tau_per_wavelength", "kappa_cm2_g", "t_rad_days", "dln_rate_dln_kappa"])
    for r in rows: w.writerow([f"{v:.3g}" for v in r])
for r in rows[::4]:
    print("tau_lambda=%9.3g  kappa=%8.2g  t_rad=%9.3g d  exponent=%+.2f" % r)
