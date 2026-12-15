"""Compare the MARCS cooling-time numbers with what the thermostat model needs.

1. metal sensitivity of the thin-layer x at FIXED (Teff, log g)  -> 'a' of PR #22
2. the same along the luminosity track (Teff shifts with [M/H] included)
3. plug the computed log x0(dK) and gamma_eff into the PR #12 profile model
   (run_mixed_profile.band) and compare beta / amplitude slope with the PR #11
   observed profile (XGBoost, Miras removed)
-> theory/results/atmos_metal_sens.csv, atmos_model_vs_obs.csv, atmos_x.png
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from lsptheory import atmos as A  # noqa: E402
import run_atmos_x as X  # noqa: E402
from run_mixed_profile import band  # noqa: E402

OUT = ROOT / "results"
REPO = ROOT.parent
TAUS = [-3.0, -2.0, -1.0]
# PR #12 assumed log x0 per band (docs/stage3_mixed_report.md table)
ASSUMED = [(1.7, -1.5), (0.0, 0.125), (-1.25, 1.25)]


def fixed_sens():
    rows = []
    om = 2 * np.pi / (440 * 86400)
    for teff in [3300, 3600, 3900, 4250]:
        for logg in [0.0, 0.5, 1.0]:
            vals = {}
            for mh in X.MHS:
                m = X.load(teff, logg, mh)
                if m is None:
                    continue
                q = X.quantities(m, om)
                vals[mh] = {t: (q.logx_Hm.iloc[np.argmin(abs(q.lgtau - t))], q.logx_R.iloc[np.argmin(abs(q.lgtau - t))])
                            for t in TAUS}
            mhs = sorted(v for v in vals if -1.0 <= v <= 0.25)
            if len(mhs) < 3:
                continue
            for t in TAUS:
                yH = [vals[v][t][0] for v in mhs]; yR = [vals[v][t][1] for v in mhs]
                rows.append(dict(teff=teff, logg=logg, lgtau=t, dlogx_dmh_Hm=np.polyfit(mhs, yH, 1)[0],
                                 dlogx_dmh_R=np.polyfit(mhs, yR, 1)[0], n_mh=len(mhs)))
    return pd.DataFrame(rows)


def track_sens(T):
    base = T[(T.mass == 1.0) & (T.dteff == 0) & (T.l_over_H > 6)]
    rows = []
    for dK, g in base.groupby("dK"):
        g = g[(g.mh >= -1.0) & (g.mh <= 0.25)]
        if len(g) < 3:
            continue
        r = dict(dK=dK)
        for t in TAUS:
            r[f"slope_Hm_{t:+.0f}"] = np.polyfit(g.mh, g[f"logxHm_{t:+.0f}"], 1)[0]
            r[f"logx_Hm_{t:+.0f}_at-0.25"] = float(np.interp(-0.25, g.mh, g[f"logxHm_{t:+.0f}"]))
            r[f"logx_R_{t:+.0f}_at-0.25"] = float(np.interp(-0.25, g.mh, g[f"logxR_{t:+.0f}"]))
        rows.append(r)
    return pd.DataFrame(rows)


def main():
    T = pd.read_csv(OUT / "atmos_x_track.csv")
    fs = fixed_sens(); fs.to_csv(OUT / "atmos_metal_sens.csv", index=False)
    ts = track_sens(T); ts.to_csv(OUT / "atmos_track_sens.csv", index=False)
    pd.set_option("display.width", 220)
    print("fixed (Teff, logg): d log x / d[M/H]\n", fs.groupby("lgtau")[["dlogx_dmh_Hm", "dlogx_dmh_R"]].describe().round(3))
    print(ts.round(3).to_string(index=False))

    obs = pd.read_csv(REPO / "results/stage3_agb/beta_profile.csv")
    obs = obs[(obs.mh == "mh_xgboost") & (obs.sel == "noMira")].copy()
    obs["dK"] = 0.5 * (obs.dK_lo + obs.dK_hi)
    rows = []
    for _, o in obs.iterrows():
        dK = float(np.clip(o.dK, ts.dK.min(), ts.dK.max()))
        k = np.argmin(abs(ts.dK - dK))
        for t in TAUS:
            lx = float(ts[f"logx_Hm_{t:+.0f}_at-0.25"].iloc[k])
            gam = float(-ts[f"slope_Hm_{t:+.0f}"].iloc[k])
            mod = band(lx, gamma=max(gam, 0.01))
            rows.append(dict(dK=o.dK, lgtau=t, log_x0=lx, gamma_eff=gam, beta_obs=o.beta, beta_se=o.se,
                             amp_obs=o.amp_slope, beta_model=mod["beta_det"], onset_model=mod["onset_slope"],
                             amp_model=mod["amp_slope"]))
        # PR #12 assumed x0 for reference
        lx12 = float(np.interp(o.dK, [a for a, _ in ASSUMED][::-1], [b for _, b in ASSUMED][::-1]))
        mod = band(lx12)
        rows.append(dict(dK=o.dK, lgtau=np.nan, log_x0=lx12, gamma_eff=0.7, beta_obs=o.beta, beta_se=o.se,
                         amp_obs=o.amp_slope, beta_model=mod["beta_det"], onset_model=mod["onset_slope"],
                         amp_model=mod["amp_slope"]))
    R = pd.DataFrame(rows); R.to_csv(OUT / "atmos_model_vs_obs.csv", index=False)
    print(R.round(3).to_string(index=False))
    figure(T, ts, R)


def figure(T, ts, R):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    P = pd.read_csv(OUT / "atmos_x_profiles.csv")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    cols = {2.0: "#7a9cc6", 0.0: "#1f4e8c", -1.5: "#c0562b"}
    for dK, c in cols.items():
        p = P[(P.mh == -0.25) & (P.mass == 1.0) & (np.isclose(P.dK, dK))]
        if len(p) == 0:
            continue
        lab = {2.0: "faint RGB (dK=+2)", 0.0: "RGB tip (dK=0)", -1.5: "bright AGB (dK=-1.5)"}[dK]
        ax[0].plot(p.lgtau, p.logx_Hm, color=c, lw=2, label=lab + ", H- only")
        ax[0].plot(p.lgtau, p.logx_R, color=c, lw=1, ls="--")
        ax[0].plot(p.lgtau, p.logx_thick, color=c, lw=1, ls=":")
    ax[0].axhline(0, color="k", lw=0.8); ax[0].axvspan(-5, 0, color="0.93", zorder=0)
    ax[0].set_xlabel("log tau_Rosseland (depth; left = higher up)"); ax[0].set_ylabel("log x = log(omega * cooling time)")
    ax[0].set_title("cooling vs LSP period, [M/H]=-0.25\nsolid: H- only (upper bound), dashed: all opacity, dotted: thick")
    ax[0].legend(fontsize=7, loc="lower left"); ax[0].set_ylim(-7, 2)
    for mh, c in zip([-1.0, -0.5, 0.0], ["#c0562b", "#888", "#1f4e8c"]):
        g = T[(T.mh == mh) & (T.mass == 1.0) & (T.dteff == 0) & (T.l_over_H > 6)]
        ax[1].plot(g.dK, g["logxHm_-2"], color=c, lw=2, label=f"MARCS, tau=0.01, [M/H]={mh:+.1f}")
    ax[1].plot([a for a, _ in ASSUMED], [b for _, b in ASSUMED], "k*--", ms=10, label="assumed in PR #12")
    ax[1].axhline(0, color="k", lw=0.8); ax[1].invert_xaxis()
    ax[1].set_xlabel("dK (mag below RGB tip; left = brighter)"); ax[1].set_ylabel("log x0 of the thin layer")
    ax[1].set_title("needed x0 ~ 1 at the tip vs computed"); ax[1].legend(fontsize=7)
    r = R[R.lgtau == -2.0]
    ax[2].errorbar(r.dK, r.beta_obs, r.beta_se * 2, fmt="ko", label="observed beta (PR #11, no Miras)")
    ax[2].plot(r.dK, r.beta_model, "o-", color="#1f4e8c", label="thermostat with MARCS x0 (tau=0.01)")
    r12 = R[R.lgtau.isna()]
    ax[2].plot(r12.dK, r12.beta_model, "s--", color="0.6", label="thermostat with PR #12 assumed x0")
    ax[2].axhline(0, color="k", lw=0.8); ax[2].invert_xaxis()
    ax[2].set_xlabel("dK"); ax[2].set_ylabel("beta = d logit(LSP) / d[M/H]"); ax[2].legend(fontsize=7)
    ax[2].set_title("metal effect on LSP occurrence")
    fig.tight_layout(); fig.savefig(OUT / "atmos_x.png", dpi=130)


if __name__ == "__main__":
    main()
