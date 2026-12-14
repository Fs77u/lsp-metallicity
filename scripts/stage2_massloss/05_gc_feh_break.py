"""Stage 2 / mass loss, step 5: does the GC LSP fraction drop below [Fe/H] ~ -1.5?

Test of the theory-thread prediction (atmospheric thermal non-equilibrium
cycle switched by molecular cooling): LSPs should become rare at [M/H] < -1.5.
Uses the GC members from 04_gc_lsp.py (score_lpv >= 3, M_RP < -2, as in the
field sample), finer [Fe/H] bins, and a broken-line logistic model
  logit p = c + b1*([Fe/H]+1.5) + b2*min([Fe/H]+1.5, 0) + controls
where b2 > 0 means the LSP fraction falls more steeply on the metal-poor side
(the predicted drop). Errors from cluster bootstrap.
Outputs: results/stage2_massloss/gc_feh_break_bins.csv, gc_feh_break_fit.csv, fig_gc_feh_break.png
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls, wilson  # noqa: E402

OUT = ROOT / "results" / "stage2_massloss"


def design(x, knot, controls=True):
    z = x["feh"] - knot
    cols = [np.ones(len(x)), z, np.minimum(z, 0)]
    if controls:
        cols += [x["M_RP"] + 3, np.log10(np.clip(x["a_dom"], 0.005, None)) + 1.3]
    return np.column_stack(cols)


def main():
    d = pd.read_csv(OUT / "gc_lpv_members.csv")
    d = d[np.isfinite(d["feh"]) & (d["M_RP"] < -2) & (d["score_lpv"] >= 3)].copy()
    rows = []
    for b, g in d.groupby(pd.cut(d["feh"], [-2.5, -2.0, -1.75, -1.5, -1.25, -1.0, -0.75, -0.5, 0.0]), observed=True):
        p, lo, hi = wilson(g["lsp_any"].sum(), len(g))
        rows.append(dict(bin=str(b), mid=b.mid, n=len(g), n_lsp=int(g["lsp_any"].sum()), frac=p, lo68=lo, hi68=hi,
                         n_cluster=g["cluster"].nunique(), clusters=";".join(sorted(g["cluster"].unique()))[:200]))
    bins = pd.DataFrame(rows)
    bins.to_csv(OUT / "gc_feh_break_bins.csv", index=False)
    print(bins.drop(columns="clusters").round(3).to_string(index=False))

    rng = np.random.default_rng(2)
    cl = d["cluster"].unique()
    res = []
    for knot in [-1.75, -1.5, -1.25]:
        for ctrl in [False, True]:
            b0, _ = logistic_irls(design(d, knot, ctrl), d["lsp_any"].astype(float))
            bs = []
            for _ in range(500):
                bb = pd.concat([d[d["cluster"] == c] for c in rng.choice(cl, len(cl))])
                try:
                    bs.append(logistic_irls(design(bb, knot, ctrl), bb["lsp_any"].astype(float))[0])
                except np.linalg.LinAlgError:
                    pass
            bs = np.array(bs)
            for i, t in enumerate(["const", "slope_metalrich", "extra_slope_metalpoor"]):
                res.append(dict(knot=knot, controls=ctrl, term=t, beta=b0[i], se=bs[:, i].std(),
                                z=b0[i] / bs[:, i].std(), frac_gt0=(bs[:, i] > 0).mean(),
                                n=len(d), n_cluster=len(cl)))
    fit = pd.DataFrame(res)
    fit.to_csv(OUT / "gc_feh_break_fit.csv", index=False)
    print(fit.round(3).to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.errorbar(bins["mid"], bins["frac"], yerr=[bins["frac"] - bins["lo68"], bins["hi68"] - bins["frac"]], fmt="o-")
    for _, r in bins.iterrows():
        ax.annotate(f"{r['n_lsp']}/{r['n']} ({r['n_cluster']} GC)", (r["mid"], r["frac"]), fontsize=7,
                    xytext=(3, 5), textcoords="offset points")
    ax.axvline(-1.5, ls="--", c="gray")
    ax.set_xlabel("[Fe/H] (Harris 2010)")
    ax.set_ylabel("LSP fraction (score_lpv>=3, M_RP<-2)")
    ax.set_title("GC member LPVs: is there a drop below [Fe/H]=-1.5?", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig_gc_feh_break.png", dpi=130)


if __name__ == "__main__":
    main()
