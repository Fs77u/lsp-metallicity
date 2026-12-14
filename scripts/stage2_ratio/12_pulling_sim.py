"""Stage 2 / ratio: can period-search 'pulling' alone make integer ratios?

Mechanism tested: a non-sinusoidal LSP has harmonics k*f_L; if a semi-regular (finite
coherence) pulsation peak overlaps harmonic N, an OGLE-like prewhitening search may
report the pulsation period at exactly P_LSP/N.

For each light curve of lc_tests.csv (integer + control groups) we keep the real OGLE
time stamps and noise, inject
  LSP  = the star's own fitted Fourier series k<=6 (+ k=7..12 extrapolated as a power law
         in k with random phases when K=12; an upper bound because k>=5 is noise-dominated)
  puls = sinusoid, amplitude = fitted, true ratio uniform in N +- 0.5, phase diffusing with
         coherence time tau
then run three prewhitening steps (Lomb-Scargle peak + sinusoid removal) and measure the
recovered ratio. Also computes the seasonal coherence statistic R used on real data, so tau
can be read off from the observed R.
Output: results/stage2_ratio/pulling_sim.csv, pulling_sim_summary.csv
"""
from pathlib import Path
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml import ogle3  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
OUT = ROOT / "results" / "stage2_ratio"
LC = ROOT / "data" / "ogle3" / "lmc" / "photI"
CONFIGS = [(tau, K) for tau in (30, 100, 300, 1000, np.inf) for K in (6, 12)]
NREAL = 3


def peak(t, y, fmin=1 / 3000, fmax=0.1):
    base = t.max() - t.min()
    f = np.arange(fmin, fmax, 1 / (10 * base))
    ls = LombScargle(t, y)
    i = np.argmax(ls.power(f))
    ff = np.linspace(f[max(i - 1, 0)], f[min(i + 1, len(f) - 1)], 101)
    return ff[np.argmax(ls.power(ff))]


def prew(t, y, f):
    Zm = np.array([np.ones_like(t), np.cos(2 * np.pi * f * t), np.sin(2 * np.pi * f * t)]).T
    return y - Zm @ np.linalg.lstsq(Zm, y, rcond=None)[0]


def run(cfg):
    import importlib
    lct = importlib.import_module("11_lightcurve_tests")
    tau, K = cfg
    rng = np.random.default_rng(int(1000 * (K + (tau if np.isfinite(tau) else 9999))))
    S = pd.read_csv(OUT / "lc_tests.csv")
    S = S[S.grp != "far"]
    T = pd.read_csv(OUT / "ogle3_lmc_ratios.csv").drop_duplicates("id").set_index("id")
    rows = []
    for _, s in S.iterrows():
        d = np.loadtxt(LC / f"{s.id}.dat", ndmin=2)
        t, m = d[:, 0], d[:, 1]
        t0 = t.mean()
        fL = ogle3.refine_lsp(t, m, T.loc[s.id].PL)
        c, *_ = np.linalg.lstsq(ogle3.design(t, fL, 6, t0), m, rcond=None)
        a, b = c[3::2].copy(), c[4::2].copy()
        if K > 6:
            amp = np.hypot(a, b)
            k = np.arange(2, 7)
            sl = np.polyfit(np.log(k), np.log(amp[1:] + 1e-6), 1)
            for kk in range(7, K + 1):
                A = np.exp(np.polyval(sl, np.log(kk)))
                ph = rng.uniform(0, 2 * np.pi)
                a, b = np.append(a, A * np.cos(ph)), np.append(b, A * np.sin(ph))
        sig = s.noise * np.sqrt(s.n / 2)
        lsp = sum(a[k - 1] * np.cos(2 * np.pi * k * fL * t) + b[k - 1] * np.sin(2 * np.pi * k * fL * t)
                  for k in range(1, len(a) + 1))
        dt = np.diff(t, prepend=t[0])
        for _ in range(NREAL):
            rtrue = s.N + rng.uniform(-0.5, 0.5)
            fp = rtrue * fL
            ph = np.cumsum(rng.normal(0, np.sqrt(2 * dt / tau))) if np.isfinite(tau) else 0 * t
            puls = s.Ap_fit * np.cos(2 * np.pi * fp * t + ph + rng.uniform(0, 2 * np.pi))
            y = lsp + puls + rng.normal(0, sig, len(t))
            found, yy = [], y.copy()
            for _ in range(3):
                f = peak(t, yy); found.append(f); yy = prew(t, yy, f)
            fl = min(found, key=lambda f: abs(np.log(f / fL)))
            fq = min(found, key=lambda f: abs(np.log(f / fp)))
            ok = abs(np.log(fq / fp)) < 0.03 and abs(np.log(fl / fL)) < 0.05
            R, _ = lct.season_coherence(t, puls + rng.normal(0, sig, len(t)), fp, fL)
            rows.append((s.id, tau, K, rtrue, fq / fl if ok else np.nan, R))
    return rows


def main():
    with Pool(4) as p:
        res = sum(p.map(run, CONFIGS), [])
    D = pd.DataFrame(res, columns=["id", "tau", "K", "rtrue", "rmeas", "R"])
    D.to_csv(OUT / "pulling_sim.csv", index=False)
    summ = []
    for (tau, K), G in D.groupby(["tau", "K"]):
        g = G.dropna(subset=["rmeas"])
        pm = (np.abs(g.rmeas - np.round(g.rmeas)) < 0.03).mean()
        pt = (np.abs(g.rtrue - np.round(g.rtrue)) < 0.03).mean()
        summ.append(dict(tau=tau, K=K, n=len(g), recovered=round(len(g) / len(G), 2),
                         frac_int_meas=round(pm, 4), frac_int_true=round(pt, 4),
                         excess=round(pm / 0.06, 2), median_R=round(G.R.median(), 3)))
    S = pd.DataFrame(summ)
    S.to_csv(OUT / "pulling_sim_summary.csv", index=False)
    print(S.to_string())


if __name__ == "__main__":
    main()
