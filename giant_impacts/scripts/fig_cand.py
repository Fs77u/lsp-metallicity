import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts"); from vet import fit_bumps, shape
sid = sys.argv[1]
d = pd.read_csv(f"data/lc/{sid}.csv").sort_values("g_obs_time"); d = d[d.g_flux_over_error > 0.3*d.g_flux_over_error.median()]
t = d.g_obs_time.values; F = d.g_flux.values; med = np.median(F); y = F/med - 1; e = np.maximum(d.g_flux_error.values/med, 0.006)
b5, p5, b6, p6 = fit_bumps(t, y, e); tt = np.linspace(t.min(), t.max(), 2000)
fig, ax = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True, dpi=150)
ax[0].errorbar(t, y, e, fmt=".", color="k", ms=3, lw=.5, label="Gaia G")
for p, lab, c in ((p5, f"impact template (instant rise), BIC {b5:.0f}", "C3"), (p6, f"slow rise tr={p6[2]} d, BIC {b6:.0f}", "C0")):
    x = shape(t, p[0], p[1], p[2]); X = np.c_[np.ones(len(t)), x]; q = np.linalg.lstsq(X/e[:, None], y/e, rcond=None)[0]
    ax[0].plot(tt, q[0] + q[1]*shape(tt, p[0], p[1], p[2]), c, label=lab)
ax[0].set_ylabel("relative flux - 1"); ax[0].legend(fontsize=7); ax[0].set_title(f"Gaia DR4 {sid}", fontsize=9)
for b, c in (("bp", "C0"), ("rp", "C3")):
    h = d[np.isfinite(d[f"{b}_flux"])]; yb = h[f"{b}_flux"]/h[f"{b}_flux"].median() - 1
    ax[1].plot(h[f"{b}_obs_time"], yb, ".", c=c, ms=3, label=b.upper())
ax[1].set_ylim(-0.3, 0.5); ax[1].legend(fontsize=7); ax[1].set_xlabel("Gaia time (BJD-2455197.5)"); ax[1].set_ylabel("relative flux - 1")
plt.tight_layout(); plt.savefig(f"figs/cand_{sid}.png")
