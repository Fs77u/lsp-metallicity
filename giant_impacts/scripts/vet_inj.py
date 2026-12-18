"""Efficiency loss of the post-hoc vetting V2 (rise-time test) on injected impacts that pass S4."""
import sys; sys.argv = ["sim.py", "0", sys.argv[1] if len(sys.argv) > 1 else "7"]
src = open("scripts/sim.py").read(); exec(src[:src.index("rows = []")])
sys.path.insert(0, "scripts"); from vet import fit_bumps, shape
out = []; NT = 600
while len(out) < NT:
    hs = pop.sample(1, random_state=int(rng.integers(1e9))).iloc[0]
    t = cad[rng.integers(len(cad))]; L0, th = IMP[rng.integers(len(IMP))]
    th = max(th, 0.5); tau = th/np.log(2); t0 = rng.uniform(t[0] - 5*th, t[-1])
    MG = hs.phot_g_mean_mag + 5*np.log10(hs.parallax/100)
    fG = L0*bandfrac(TB, "G") / (10**(-0.4*(MG - 4.67))*bandfrac(5772, "G"))
    x = np.where(t >= t0, np.exp(-(t - t0)/tau), 0.0); sg = sig_fov(hs.phot_g_mean_mag)
    if fG*x.max() < 3*sg: continue
    y = fG*x + rng.normal(0, sg, len(t)); e = np.full(len(t), sg)
    b, p5 = bic_fits(t, y, e)
    if p5 is None: continue
    dbic = min(b[k] for k in ("M0", "M1", "M2", "M3", "M4")) - b["M5"]
    xf = shape(t, p5[0], p5[1])
    if not (dbic > 10 and 15 <= p5[1]*np.log(2) <= 3000 and p5[3]*xf.max() >= 3*sg): continue
    b5, q5, b6, q6 = fit_bumps(t, y, e)
    out.append(dict(th=th, fG=fG, dbic=dbic, dbic56=b5 - b6, fail=b6 < b5 - 10))
    if len(out) % 50 == 0: print(len(out), np.mean([o["fail"] for o in out]), flush=True)
pd.DataFrame(out).to_parquet(f"data/vet_inj_{sys.argv[2]}.parquet")
