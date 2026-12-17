"""Step A of the pre-registration: model prediction of the metallicity slope of the
circularization cut-off period at fixed Teff, BEFORE looking at any Gaia data.

Main-sequence convective envelopes are integrated inward from the photosphere with the
MESA r12778 opacity/EOS tables and KWW mixing-length theory (theory/lsptheory/envelope.py),
at fixed (Teff, log g, M) for several metallicities.  We record
  d      = 1 - r_bcz/R           fractional depth of the convective envelope
  Menv   = M - M_r(bcz)          convective envelope mass [Msun]
  tau_c  = H_p / v_c at r_bcz + H_p/2   convective turnover time [d]
and turn them into a predicted gamma = d ln Pcut / d[M/H] in two ways:
  (Z) Zahn equilibrium tide:  ln Pcut = 3/16 [ln(Menv/M) - ln tau_c] + const  (fixed M, R, age)
  (E) empirical mapping: at solar Z, fit ln Pcut(Teff) = a + b ln X(Teff) to the observed
      Bashi+2023 cut-off law (6.5 d at 5700 K -> 2.5 d at 6800 K, linear) and apply it at
      other [M/H]:  gamma = b * d ln X / d[M/H].
Run:  python circularization/scripts/00_model_prediction.py
"""
import itertools, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "theory"))
from lsptheory import envelope as ev  # noqa: E402

G, MSUN, RSUN, LSUN, SIG = ev.G, ev.MSUN, ev.RSUN, ev.LSUN, ev.SIGMA_SB
ZSUN = 0.017            # GS98 mixture of the opacity tables
OUT = ROOT / "circularization" / "results"


def bcz_props(Teff, logg, M, mh, alpha=1.9):
    Z = ZSUN * 10 ** mh
    R = np.sqrt(G * M * MSUN / 10 ** logg) / RSUN
    L = 4 * np.pi * (R * RSUN) ** 2 * SIG * Teff ** 4 / LSUN
    p = ev.EnvParams(M=M, L=L, alpha=alpha, Z=Z, M_core=1e-3, r_core=1e-3, tau_top=1e-4, dlnP=0.02)
    _, out = ev.integrate(p, Teff, keep=True, stop_T=1.2e7)
    pr = ev._pack(out)
    conv = pr["nabla_rad"] > pr["nabla_ad"]
    below = pr["tau"] > 2 / 3
    idx = np.where(conv & below)[0]
    if len(idx) == 0:
        return None
    # outer convective zone: contiguous convective run that starts nearest the surface
    i0 = idx[0]
    i = i0
    while i + 1 < len(conv) and conv[i + 1]:
        i += 1
    if i + 1 >= len(conv):
        return None  # did not reach the bottom
    # linear interpolation of the boundary in lnP
    f = (pr["nabla_rad"] - pr["nabla_ad"])[i:i + 2]
    w = f[0] / (f[0] - f[1])
    rb = pr["r"][i] + w * (pr["r"][i + 1] - pr["r"][i])
    Mb = pr["Mr"][i] + w * (pr["Mr"][i + 1] - pr["Mr"][i])
    Rph = float(np.interp(2 / 3, pr["tau"], pr["r"]))
    # turnover time half a pressure scale height above the base
    rt = rb + 0.5 * pr["Hp"][i] / RSUN
    j = np.argmin(np.abs(pr["r"][: i + 1] - rt))
    tau_c = pr["Hp"][j] / max(pr["vc"][j], 1e-3) / 86400
    return dict(Teff=Teff, logg=logg, M=M, mh=mh, alpha=alpha, R=Rph, d=1 - rb / Rph,
                Menv=M - Mb, tau_c=tau_c, T_bcz=float(np.exp(pr["lnT"][i])))


def main():
    teffs = np.arange(5500, 6851, 100.0)
    mhs = [-1.0, -0.5, -0.25, 0.0, 0.25]
    rows = []
    cases = [(4.35, 1.0, 1.9)] + [(4.2, 1.0, 1.9), (4.5, 1.0, 1.9), (4.35, 0.85, 1.9), (4.35, 1.15, 1.9),
                                  (4.35, 1.0, 1.6), (4.35, 1.0, 2.2)]
    from multiprocessing import Pool
    jobs = [(c, mh, teffs) for c in cases for mh in mhs]
    with Pool(4) as pool:
        for part in pool.imap_unordered(_job, jobs):
            rows += part
    import pandas as pd
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "model_envelopes.csv", index=False)

    # predictions
    pc = lambda T: 6.5 + (2.5 - 6.5) * (T - 5700) / (6800 - 5700)  # Bashi+2023 linear law [d]
    res = {}
    for case, g in df.groupby("case"):
        sol = g[g.mh == 0].set_index("Teff")
        out = {}
        # Zahn equilibrium tide at fixed Teff: 3/16 d ln(Menv/tau_c)/d[M/H]
        lx = np.log(g.Menv / g.tau_c)
        out["Zahn"] = slope_mh(g.assign(y=3 / 16 * lx))
        for name, col in [("E_depth", "d"), ("E_Menv", "Menv"), ("E_Menv_over_tauc", None)]:
            x = np.log(sol[col]) if col else np.log(sol.Menv / sol.tau_c)
            Ts = sol.index.values
            m = (Ts >= 5700) & (Ts <= 6800)
            b = np.polyfit(x.values[m], np.log(pc(Ts[m])), 1)[0]
            y = np.log(g[col]) if col else np.log(g.Menv / g.tau_c)
            out[name] = b * slope_mh(g.assign(y=y))
            out[name + "_b"] = b
        res[case] = out
    # also the Zahn-predicted Teff dependence at solar Z, to compare with the observed law
    g0 = df[(df.case == "logg4.35_m1.0_a1.9") & (df.mh == 0)].set_index("Teff")
    zt = 3 / 16 * np.log(g0.Menv / g0.tau_c)
    res["Zahn_lnPcut_5700_minus_6800"] = float(zt.loc[5700] - zt.loc[6800])
    res["observed_lnPcut_5700_minus_6800"] = float(np.log(6.5 / 2.5))
    (OUT / "model_prediction.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


def _job(a):
    (logg, mfac, alpha), mh, teffs = a
    rows = []
    for T in teffs:
        M = mfac * (T / 5777.0) ** 2.0
        try:
            r = bcz_props(T, logg, M, mh, alpha)
        except Exception as e:  # noqa: BLE001
            print("fail", T, logg, mh, e, flush=True)
            r = None
        if r:
            r["case"] = f"logg{logg}_m{mfac}_a{alpha}"
            rows.append(r)
            print(f"{r['case']:20s} T={T:.0f} [M/H]={mh:+.2f} d={r['d']:.4f} Menv={r['Menv']:.2e} tau_c={r['tau_c']:.2f}d", flush=True)
    return rows


def slope_mh(g, lo=5700, hi=6500):
    """Mean d y / d[M/H] at fixed Teff over [lo,hi], least squares over -1..+0.25."""
    s = []
    for T, gg in g.groupby("Teff"):
        if lo <= T <= hi and gg.mh.nunique() >= 4:
            s.append(np.polyfit(gg.mh, gg.y, 1)[0])
    return float(np.mean(s)) if s else float("nan")


if __name__ == "__main__":
    main()
