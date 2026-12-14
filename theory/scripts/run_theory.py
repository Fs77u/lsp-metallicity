"""Run the theory scans and write results/ (CSV + PNG).

  python theory/scripts/run_theory.py [--n 6000] [--quick]

Outputs
  results/beta_by_lbin.csv     metallicity slope of LSP log-odds per luminosity bin,
                               for each model variant (sensitivity scan)
  results/frac_grid.csv        LSP / wind fractions in ([M/H], L) cells
  results/integer_ratio.csv    cycle-length / P_puls distribution near integers
  results/regime_map.png       shell outcomes in the (Gamma_dust, shock speed) plane
  results/frac_vs_mh.png       LSP fraction vs [M/H] by luminosity bin, main variants
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent.parent))

from lsptheory import candidates, star  # noqa: E402
from lsptheory.population import PopConfig, run  # noqa: E402
from lsptheory.shell import ShellParams, classify, simulate  # noqa: E402
from lspml.stats import logistic_irls  # noqa: E402

OUT = HERE.parent / "results"
# luminosity bins matched to the observed split (M_RP = -2 and the TRGB ~ -3.8)
LBINS = [("faint M_RP>-2", float(star.l_from_mrp(-2.0)) * 0.43, float(star.l_from_mrp(-2.0))),
         ("upperRGB -3.8<M_RP<-2", float(star.l_from_mrp(-2.0)), float(star.l_from_mrp(-3.8))),
         ("AGB M_RP<-3.8", float(star.l_from_mrp(-3.8)), 15000.0)]

VARIANTS = {
    "dust_g0.7": PopConfig(gam0=0.7),
    "dust_g1.0": PopConfig(gam0=1.0),
    "dust_g1.4": PopConfig(gam0=1.4),
    "dust_g1.0_rkz2.4": PopConfig(gam0=1.0, shell_kw=dict(r_kz=2.4)),
    "dust_g1.0_drag5": PopConfig(gam0=1.0, shell_kw=dict(tau_drag=5.0)),
    "heat_g0.45_dz0.5": PopConfig(gam0=0.15, gam_th0=0.45, d_z=0.5),
    "heat_g0.60_dz0.5": PopConfig(gam0=0.15, gam_th0=0.60, d_z=0.5),
    "heat_g0.30_dz1.0": PopConfig(gam0=0.15, gam_th0=0.30, d_z=1.0),
}


def beta_table(name, d):
    rows = []
    lab = d["label"]
    for bname, lo, hi in LBINS:
        s = (d["L"] >= lo) & (d["L"] < hi)
        y = (lab[s] == "lsp").astype(float)
        row = dict(variant=name, lbin=bname, n=int(s.sum()), frac_lsp=float(y.mean()),
                   frac_wind=float(np.mean(lab[s] == "wind")),
                   ratio_median=float(np.nanmedian(d["ratio"][s & (lab == "lsp")]))
                   if np.any(s & (lab == "lsp")) else np.nan)
        if 5 <= y.sum() <= len(y) - 5:
            X = np.column_stack([np.ones(s.sum()), d["mh"][s], np.log10(d["L"][s])])
            b, se = logistic_irls(X, y)
            row.update(beta_mh=b[1], se_mh=se[1])
        else:
            row.update(beta_mh=np.nan, se_mh=np.nan)
        # dust-obscuration amplitude trend among LSP stars (d log amp / d[M/H])
        m = s & (lab == "lsp") & (d["amp"] > 0)
        if m.sum() > 10:
            row["dlogamp_dmh"] = float(np.polyfit(d["mh"][m], np.log10(d["amp"][m]), 1)[0])
        rows.append(row)
    return rows


def regime_map(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    G = np.linspace(0.0, 1.3, 14)
    U = np.linspace(0.35, 1.0, 14)
    gg, uu = np.meshgrid(G, U)
    n = gg.size
    P = star.p_puls_in_tdyn()
    p = ShellParams(P=np.full(n, P), u_s=uu.ravel(), gam_d=gg.ravel(), r_c=np.full(n, 1.9),
                    tau_d=np.full(n, 1.0), gam_th=np.zeros(n))
    res = simulate(p, t_total=600, seed=5)
    lab, ratio = classify(res, P)
    code = {"quiet": 0, "short": 1, "lsp": 2, "wind": 3}
    z = np.array([code[x] for x in lab]).reshape(gg.shape)
    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    cmap = matplotlib.colors.ListedColormap(["#d9d9d9", "#9ecae1", "#3182bd", "#de2d26"])
    ax.pcolormesh(G, U, z, cmap=cmap, vmin=-0.5, vmax=3.5, shading="nearest")
    r = ratio.reshape(gg.shape)
    for i in range(len(U)):
        for j in range(len(G)):
            if np.isfinite(r[i, j]) and z[i, j] == 2:
                ax.text(G[j], U[i], f"{r[i, j]:.0f}", ha="center", va="center", fontsize=6, color="white")
    ax.set_xlabel("Γ_dust (radiation / gravity on a fully dusty shell)")
    ax.set_ylabel("post-shock speed u_s [v_K]")
    ax.set_title("grey: no dusty cycle  blue: LSP (number = P_LSP/P_puls)  red: wind", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return pd.DataFrame(dict(gam_d=gg.ravel(), u_s=uu.ravel(), label=lab, ratio=ratio))


def frac_plot(results, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    edges = np.arange(-1.5, 0.51, 0.25)
    fig, axes = plt.subplots(1, len(LBINS), figsize=(11, 3.4), sharey=True)
    for (bname, lo, hi), ax in zip(LBINS, axes):
        for name, d in results.items():
            s = (d["L"] >= lo) & (d["L"] < hi)
            idx = np.digitize(d["mh"][s], edges) - 1
            fr = [np.mean(d["label"][s][idx == k] == "lsp") if np.any(idx == k) else np.nan
                  for k in range(len(edges) - 1)]
            ax.plot(0.5 * (edges[1:] + edges[:-1]), fr, marker="o", ms=3, label=name)
        ax.set_title(bname, fontsize=9)
        ax.set_xlabel("[M/H]")
    axes[0].set_ylabel("model LSP fraction")
    axes[-1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=6000)
    ap.add_argument("--quick", action="store_true", help="2 variants, small n (smoke test)")
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    variants = VARIANTS if not a.quick else {k: VARIANTS[k] for k in ("dust_g1.0", "heat_g0.45_dz0.5")}
    n = a.n if not a.quick else 600
    rng = np.random.default_rng(11)
    L = 10 ** rng.uniform(np.log10(LBINS[0][1]), np.log10(LBINS[-1][2]), n)
    mh = rng.uniform(-1.5, 0.5, n)
    rows, results, ints = [], {}, []
    for name, cfg in variants.items():
        d = run(L, mh, cfg, seed=3, t_total=600 if not a.quick else 250)
        results[name] = d
        rows += beta_table(name, d)
        P = d["P"][0]
        for i in np.nonzero(d["label"] == "lsp")[0]:
            for x in d["res"].intervals(i) / P:
                ints.append((name, x))
        print(name, "done", flush=True)
    bt = pd.DataFrame(rows)
    bt.to_csv(OUT / "beta_by_lbin.csv", index=False)
    print(bt.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    iv = pd.DataFrame(ints, columns=["variant", "cycle_over_P"])
    iv["dist_int"] = np.abs(iv.cycle_over_P - np.round(iv.cycle_over_P))
    it = iv.groupby("variant").agg(n=("dist_int", "size"),
                                   frac_within_0p1=("dist_int", lambda x: float(np.mean(x < 0.1))))
    it["uniform_expectation"] = 0.2
    it.to_csv(OUT / "integer_ratio.csv")
    print(it)
    frac_plot({k: results[k] for k in results if k in ("dust_g1.0", "heat_g0.45_dz0.5", "dust_g1.4")},
              OUT / "frac_vs_mh.png")
    regime_map(OUT / "regime_map.png").to_csv(OUT / "regime_map.csv", index=False)
    cand = pd.DataFrame(candidates.SUMMARY)
    cand["binary_beta_-1to0.5"] = candidates.binary_beta()
    cand.to_csv(OUT / "candidates.csv", index=False)
    print("binary beta per dex:", round(candidates.binary_beta(), 2),
          " r for ratio 8:", round(float(candidates.kepler_radius_for_ratio(8)), 2))


if __name__ == "__main__":
    main()
