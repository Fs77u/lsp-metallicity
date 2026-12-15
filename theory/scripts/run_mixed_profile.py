"""Luminosity profile of the thermostat model (answer to PR #11's puzzle).

The thin layer's cooling time t_c compared with the LSP period sets the
regime, x = omega t_c = x0(L) * Z^-gamma   (more metals -> faster cooling):
  linear damping   D1 = q * 2x/(1+x^2)       (Newtonian cooling; peaks at x=1)
  cubic damping    D3 = Z^gamma/(1+x^2) + m  (radiative saturation works only
                                              when the layer can cool within a
                                              cycle, x <~ 1; m = metal-blind
                                              mechanical saturation)
  A^2 = (g - D0 - D1)/D3,  g lognormal; D0 = metal-blind damping that sets the
  oscillating fraction (~45 %, flat with luminosity as observed, while the median
  amplitude changes 6x: so detection is limited by onset, not by amplitude).
Consequences:
  x << 1 (fast cooling): D1 ~ 2q x ~ Z^-gamma  -> metals HELP the onset (beta_onset > 0),
                         D3 ~ Z^gamma          -> metals shrink the amplitude.
  x >> 1 (slow cooling): D1 ~ 2q/x ~ Z^+gamma  -> metals HINDER the onset (beta_onset < 0),
                         D3 -> m               -> amplitude metal-blind.
x0 is expected to grow with luminosity (lower density and cooler, extended
atmospheres cool more slowly; P_LSP grows more slowly than t_c), so the model
predicts: faint RGB beta~0 with steep amplitude slope, a beta peak where x~1,
bright AGB weak negative beta with flat amplitude -- the PR #11 pattern.
Scans log10 x0 and writes theory/results/mixed_profile.csv (+ png).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from run_mixed import logit2  # noqa: E402

OUT = ROOT / "results"


def band(log_x0, gamma=0.7, q=0.6, m=0.15, sig_g=0.5, sig_A=0.3, frac_osc=0.45, det_eff=0.95, sig_mh=0.12,
         n=60000, seed=5):
    rng = np.random.default_rng(seed)
    mh_t = rng.normal(-0.3, 0.3, n)
    Z = 10.0**mh_t
    x = 10.0**log_x0 * Z**-gamma
    g = np.exp(sig_g * rng.standard_normal(n))
    D1 = q * 2 * x / (1 + x**2)
    D3 = Z**gamma / (1 + x**2) + m
    D0 = np.quantile(g - D1, 1 - frac_osc)        # metal-blind damping: sets the oscillating fraction
    osc = g - D0 - D1 > 0
    A = np.sqrt(np.clip(g - D0 - D1, 0, None) / D3) * 10 ** (sig_A * rng.standard_normal(n))
    mh = mh_t + sig_mh * rng.standard_normal(n)
    det = A > np.quantile(A, 1 - frac_osc * det_eff)
    out = dict(log_x0=log_x0, beta_det=logit2(mh, det.astype(float)),
               amp_slope=float(np.polyfit(mh[det], np.log10(A[det]), 1)[0]),
               onset_slope=logit2(mh, osc.astype(float)), frac_det=float(det.mean()))
    for qq in (50, 75):
        c = np.percentile(A[det], qq)
        out[f"beta_q{qq}"] = logit2(mh, (det & (A > c)).astype(float))
    return out


def main():
    rows = []
    for kw in [dict(), dict(q=0.3), dict(q=1.0), dict(gamma=0.5), dict(gamma=1.0), dict(m=0.05), dict(m=0.4),
               dict(det_eff=0.7)]:
        for lx in np.round(np.arange(-1.5, 1.51, 0.25), 2):
            o = band(lx, **kw)
            o["variant"] = ",".join(f"{k}={v}" for k, v in kw.items()) or "base"
            rows.append(o)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "mixed_profile.csv", index=False)
    print(r[r.variant == "base"].round(3).to_string())
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for v, g in r.groupby("variant"):
        st = dict(lw=2.5, color="k") if v == "base" else dict(lw=1, alpha=0.6)
        ax[0].plot(g.log_x0, g.beta_det, label=v, **st)
        ax[1].plot(g.log_x0, g.amp_slope, **st)
    ax[0].set(xlabel="log10 x0  (cooling time / LSP period; grows with luminosity →)",
              ylabel="beta_det  (LSP rate vs [M/H])")
    ax[1].set(xlabel="log10 x0", ylabel="dlog10 A / d[M/H] of detected")
    for a in ax:
        a.axhline(0, color="grey", lw=0.5)
        a.axvline(0, color="grey", lw=0.5, ls=":")
    ax[0].legend(fontsize=7)
    fig.suptitle("Thermostat model: faint RGB (left) → tip → bright AGB (right)")
    fig.tight_layout()
    fig.savefig(OUT / "mixed_profile.png", dpi=130)


if __name__ == "__main__":
    main()
