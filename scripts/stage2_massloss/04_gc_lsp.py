"""Stage 2 / mass loss, step 4 (idea 6): LSP incidence in globular clusters.

Direct test of "LSP = mass-loss engine" in populations with known age,
metallicity and integrated RGB mass loss:

  * membership: DR4 LPVs within rmax of the cluster centre whose proper
    motion (chi2 < 9.21, 2 dof, including the internal dispersion
    sigma/4.74/d) and parallax (3 sigma) agree with the cluster means of
    Vasiliev & Baumgardt (2021), and RV if Gaia has one;
  * absolute magnitude from the cluster distance and Harris (2010) E(B-V);
  * LSP flag: Eq. 10 of arXiv:2310.06051 (same as stage 1), lsp_any and
    lsp_dom;
  * per cluster: N_LPV, N_LSP, [Fe/H] (Harris 2010) and the first-generation
    RGB mass loss mu_1G (Tailo et al. 2020, Table 2; 44 clusters).

Predictions written down before looking:
  P1 (engine): at fixed M_RP, the LSP fraction rises with mu_1G.
  P2 (Galactic-field extrapolation): the LSP fraction falls with [Fe/H].
In globular clusters mu_1G rises with [Fe/H] (Tailo+2020), so P1 and P2
point in opposite directions here: the GC sample can separate them.

Usage:  python scripts/stage2_massloss/04_gc_lsp.py
Inputs: data/gc_lpv_candidates.parquet (step 2), data/ext/*
Outputs: results/stage2_massloss/gc_*.csv, fig_gc_*.png
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402
from lspml.stats import logistic_irls, wilson  # noqa: E402

EXT = ROOT / "data" / "ext"
OUT = ROOT / "results" / "stage2_massloss"


def key_vb(name: str) -> str:
    t = name.split("_")
    if t[0] in ("NGC", "IC"):
        return t[0] + str(int(t[1]))
    return "".join(t[:2]).replace("-", "")


def key_harris(name: str) -> str:
    t = name.split()
    if t[0] in ("NGC", "IC"):
        return t[0] + str(int(t[1]))
    return "".join(t[:2]).replace("-", "")


def read_harris_feh() -> pd.DataFrame:
    lines = (EXT / "harris2010_mwgc.dat").read_text().splitlines()
    i0 = next(i for i, l in enumerate(lines) if "Part II" in l)
    i1 = next(i for i, l in enumerate(lines) if "Part III" in l)
    rows = []
    for l in lines[i0:i1]:
        if len(l) < 20 or l.strip().startswith(("ID", "(", "Key", "_", "*")):
            continue
        name, rest = l[:12].strip(), l[12:].split()
        if not name or not rest:
            continue
        try:
            feh = float(rest[0])
            ebv = float(rest[2])
        except (ValueError, IndexError):
            continue
        rows.append(dict(key=key_harris(name), harris_name=name, feh=feh, ebv=ebv))
    return pd.DataFrame(rows)


def read_vb() -> pd.DataFrame:
    cols = ["name", "ra", "dec", "dist", "disterr", "vlos", "vloserr", "sigma", "rmax",
            "pmra", "pmdec", "plx", "pmra_e", "pmdec_e", "pmcorr", "plx_e"]
    v = pd.read_csv(EXT / "vasiliev_baumgardt2021_gc.txt", sep=r"\s+", comment="#", names=cols)
    v["key"] = v["name"].map(key_vb)
    return v


def read_tailo() -> pd.DataFrame:
    t = pd.read_csv(EXT / "tailo2020_table2_mu1g.csv")
    t["key"] = t["cluster"].map(lambda s: re.sub(r"^(NGC|IC)0*", r"\1", s))
    return t[["key", "mu_1g", "mu_1g_err", "m_tip_1g"]]


def members(df: pd.DataFrame, gc: pd.DataFrame) -> pd.DataFrame:
    d = df.merge(gc, left_on="cluster", right_on="name", suffixes=("", "_c"))
    s_int = d["sigma"] / (4.74 * d["dist"])               # internal PM dispersion [mas/yr]
    sx2 = d["pmra_error"] ** 2 + s_int ** 2 + d["pmra_e"] ** 2 + 0.03 ** 2
    sy2 = d["pmdec_error"] ** 2 + s_int ** 2 + d["pmdec_e"] ** 2 + 0.03 ** 2
    d["chi2_pm"] = (d["pmra"] - d["pmra_c"]) ** 2 / sx2 + (d["pmdec"] - d["pmdec_c"]) ** 2 / sy2
    d["plx_ok"] = np.abs(d["parallax"] - d["plx"]) < 3 * np.sqrt(d["parallax_error"] ** 2 + d["plx_e"] ** 2 + 0.02 ** 2)
    rv = d["radial_velocity"]
    d["rv_ok"] = ~np.isfinite(rv) | (np.abs(rv - d["vlos"]) <
                                     3 * np.sqrt(d["radial_velocity_error"].fillna(5) ** 2 + d["sigma"] ** 2 + 4))
    d["member"] = (d["chi2_pm"] < 9.21) & d["plx_ok"].fillna(True) & d["rv_ok"]
    return d


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    gc = read_vb().merge(read_harris_feh(), on="key", how="left").merge(read_tailo(), on="key", how="left")
    print(f"clusters: {len(gc)}, with [Fe/H]: {gc['feh'].notna().sum()}, with mu_1G: {gc['mu_1g'].notna().sum()}")
    df = pd.read_parquet(ROOT / "data" / "gc_lpv_candidates.parquet")
    d = members(df, gc)
    d = d[d["member"]].copy()

    P, A = g_periods_amplitudes(d)
    lspmask = is_lsp_period(P, A)
    Af = np.where(np.isfinite(A), A, -np.inf)
    dom = np.argmax(Af, axis=1)
    rows = np.arange(len(d))
    d["p_dom"] = P[rows, dom]
    d["a_dom"] = A[rows, dom]
    d["lsp_dom"] = lspmask[rows, dom]
    d["lsp_any"] = lspmask.any(axis=1)
    d["ell"] = is_ellipsoidal(d["a_dom"], rv_amplitude(d))
    dm = 5 * np.log10(d["dist"] * 1000) - 5
    ebv = d["ebv"].fillna(0)
    d["M_RP"] = d["phot_rp_mean_mag"] - dm - 1.83 * ebv     # A_RP ~ 0.59 A_V
    d["bp_rp0"] = d["phot_bp_mean_mag"] - d["phot_rp_mean_mag"] - 1.34 * ebv
    d = d[~d["ell"]]
    d.drop(columns=[c for c in d.columns if d[c].dtype == object and c not in ("cluster", "key", "harris_name", "name")]).to_csv(
        OUT / "gc_lpv_members.csv", index=False)
    print(f"members: {len(d)} LPVs in {d['cluster'].nunique()} clusters; "
          f"score_lpv>=3: {(d['score_lpv'] >= 3).sum()}")

    # per cluster table
    def agg(g):
        bright = g["M_RP"] < -2
        return pd.Series(dict(n_lpv=len(g), n_lsp=int(g["lsp_any"].sum()), n_lsp_dom=int(g["lsp_dom"].sum()),
                              n_lpv_agb=int(bright.sum()), n_lsp_agb=int(g.loc[bright, "lsp_any"].sum()),
                              feh=g["feh"].iloc[0], mu_1g=g["mu_1g"].iloc[0], mu_1g_err=g["mu_1g_err"].iloc[0],
                              dist=g["dist"].iloc[0], ebv=g["ebv"].iloc[0]))
    per = d.groupby("cluster").apply(agg, include_groups=False).reset_index().sort_values("feh")
    per.to_csv(OUT / "gc_lsp_per_cluster.csv", index=False)
    print(per.to_string(index=False))

    # pooled by [Fe/H] and by mu_1G
    res = []
    for name, col, bins in [("feh", "feh", [-2.5, -1.7, -1.3, -1.0, -0.6, 0.0]),
                            ("mu_1g", "mu_1g", [0.0, 0.15, 0.2, 0.24, 0.3])]:
        for lum, m in [("all", np.ones(len(d), bool)), ("M_RP<-2", (d["M_RP"] < -2).to_numpy()),
                       ("M_RP>=-2", (d["M_RP"] >= -2).to_numpy())]:
            dd = d[m & np.isfinite(d[col]).to_numpy()]
            for b, g in dd.groupby(pd.cut(dd[col], bins), observed=True):
                k, n = int(g["lsp_any"].sum()), len(g)
                p, lo, hi = wilson(k, n)
                res.append(dict(by=name, lum=lum, bin=str(b), mid=b.mid, n=n, n_lsp=k, frac=p, lo68=lo, hi68=hi,
                                n_clusters=g["cluster"].nunique()))
    pooled = pd.DataFrame(res)
    pooled.to_csv(OUT / "gc_lsp_pooled.csv", index=False)
    print(pooled.to_string(index=False))

    # logistic: lsp ~ feh + M_RP (+ mu_1G residual) on members
    regs = []
    dd = d[np.isfinite(d["feh"]) & np.isfinite(d["M_RP"])]
    for lab, cols, names in [
        ("feh", [dd["feh"] + 1.0, dd["M_RP"] + 3], ["feh+1", "M_RP+3"]),
    ]:
        X = np.column_stack([np.ones(len(dd))] + cols)
        b, se = logistic_irls(X, dd["lsp_any"].astype(float))
        regs.append(pd.DataFrame(dict(model=lab, term=["const"] + names, beta=b, se=se, z=b / se, n=len(dd))))
    dm_ = d[np.isfinite(d["mu_1g"]) & np.isfinite(d["M_RP"])].copy()
    if len(dm_) > 20:
        # mu_1G residual from the Tailo+2020 [Fe/H] relation separates mass loss from metallicity
        dm_["mu_res"] = dm_["mu_1g"] - (0.095 * dm_["feh"] + 0.313)
        for lab, cols, names in [
            ("mu1g", [(dm_["mu_1g"] - 0.2) * 10, dm_["M_RP"] + 3], ["mu_1g-0.2 [x0.1Msun]", "M_RP+3"]),
            ("mu1g_res+feh", [dm_["mu_res"] * 10, dm_["feh"] + 1.0, dm_["M_RP"] + 3],
             ["mu_res [x0.1Msun]", "feh+1", "M_RP+3"]),
        ]:
            X = np.column_stack([np.ones(len(dm_))] + cols)
            b, se = logistic_irls(X, dm_["lsp_any"].astype(float))
            regs.append(pd.DataFrame(dict(model=lab, term=["const"] + names, beta=b, se=se, z=b / se, n=len(dm_))))
    reg = pd.concat(regs)
    reg.to_csv(OUT / "gc_lsp_logit.csv", index=False)
    print(reg.round(3).to_string(index=False))
    plot(d, per, OUT / "fig_gc_lsp.png")


def plot(d, per, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    sc = ax[0].scatter(d["bp_rp0"], d["M_RP"], c=d["feh"], s=14, cmap="viridis")
    ax[0].scatter(d.loc[d["lsp_any"], "bp_rp0"], d.loc[d["lsp_any"], "M_RP"], s=40,
                  facecolors="none", edgecolors="r", label="LSP")
    ax[0].invert_yaxis(); ax[0].set_xlabel("(BP-RP)_0"); ax[0].set_ylabel("M_RP")
    ax[0].legend(); fig.colorbar(sc, ax=ax[0], label="[Fe/H]")
    ax[0].set_title("GC member LPVs")
    p = per[per["n_lpv"] >= 3]
    for a, col, lab in [(ax[1], "feh", "[Fe/H] (Harris 2010)"), (ax[2], "mu_1g", "RGB mass loss mu_1G [Msun] (Tailo+2020)")]:
        pp = p[np.isfinite(p[col])]
        f, lo, hi = wilson(pp["n_lsp"], pp["n_lpv"])
        a.errorbar(pp[col], f, yerr=[f - lo, hi - f], fmt="o", alpha=0.8)
        for _, r in pp.iterrows():
            if r["n_lpv"] >= 8:
                a.annotate(r["cluster"].split("_")[0] + " " + r["cluster"].split("_")[1], (r[col], r["n_lsp"] / r["n_lpv"]),
                           fontsize=6)
        a.set_xlabel(lab); a.set_ylabel("LSP fraction among member LPVs")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    print(f"wrote {path}")


if __name__ == "__main__" and "--robust" not in sys.argv:
    main()


# ---------------------------------------------------------------------------
# Robustness of the mu_1G result (run after main): stars in one cluster are not
# independent, so the main numbers are re-done with cluster bootstrap,
# leave-one-cluster-out and quality cuts.
def robustness():
    from lspml.stats import logistic_irls as fit
    d = pd.read_csv(OUT / "gc_lpv_members.csv")
    allgc = d[np.isfinite(d["feh"]) & np.isfinite(d["M_RP"]) & (d["M_RP"] < -2)].copy()
    d = allgc[np.isfinite(allgc["mu_1g"])].copy()
    d["mu_res"] = d["mu_1g"] - (0.095 * d["feh"] + 0.313)

    def betas(dd):
        out = {}
        X = np.column_stack([np.ones(len(dd)), (dd["mu_1g"] - 0.2) * 10, dd["M_RP"] + 3])
        out["mu1g"] = fit(X, dd["lsp_any"].astype(float))[0][1]
        X = np.column_stack([np.ones(len(dd)), dd["mu_res"] * 10, dd["feh"] + 1, dd["M_RP"] + 3])
        b = fit(X, dd["lsp_any"].astype(float))[0]
        out["mu_res"], out["feh_given_mu"] = b[1], b[2]
        X = np.column_stack([np.ones(len(dd)), dd["feh"] + 1, dd["M_RP"] + 3])
        out["feh_only"] = fit(X, dd["lsp_any"].astype(float))[0][1]
        return out

    rows = []
    # score_lpv >= 3 is the field-sample (stage 1) quality cut and the main case;
    # score 1 LPVs (73% of GC members) have an LSP in only 3.5% of cases against
    # ~60% for score >= 2, so mixing them in mostly measures the score mix.
    s3 = (d["score_lpv"] >= 3).to_numpy()
    cuts = {"score>=3 (main)": s3,
            "score>=3, E(B-V)<0.3": s3 & (d["ebv"] < 0.3).to_numpy(),
            "score>=3, M_RP<-3.8": s3 & (d["M_RP"] < -3.8).to_numpy(),
            "score>=3, -3.8<M_RP<-2": s3 & (d["M_RP"] >= -3.8).to_numpy(),
            "score>=3, lsp_dom flag": s3,
            "score>=2": (d["score_lpv"] >= 2).to_numpy(),
            "all scores": np.ones(len(d), bool)}
    rng = np.random.default_rng(1)
    for cut, m in cuts.items():
        dd = d[m].copy()
        if "lsp_dom" in cut:
            dd["lsp_any"] = dd["lsp_dom"]
        b0 = betas(dd)
        cl = dd["cluster"].unique()
        boots = []
        for _ in range(400):
            pick = rng.choice(cl, len(cl))
            bb = pd.concat([dd[dd["cluster"] == c] for c in pick])
            try:
                boots.append(betas(bb))
            except np.linalg.LinAlgError:
                pass
        boots = pd.DataFrame(boots)
        loo = pd.DataFrame([betas(dd[dd["cluster"] != c]) for c in cl])
        for k in b0:
            rows.append(dict(cut=cut, term=k, beta=b0[k], se_cluster_boot=boots[k].std(),
                             z_boot=b0[k] / boots[k].std(), frac_boot_gt0=(boots[k] > 0).mean(),
                             loo_min=loo[k].min(), loo_max=loo[k].max(),
                             n_star=len(dd), n_lsp=int(dd["lsp_any"].sum()), n_cluster=len(cl)))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "gc_lsp_robustness.csv", index=False)
    print(r.round(3).to_string(index=False))
    # all clusters with [Fe/H] (not only the 44 with mu_1G): LSP vs [Fe/H]
    # controlling luminosity and pulsation amplitude, cluster bootstrap
    rows = []
    for cut, m in {"score>=3": allgc["score_lpv"] >= 3, "score>=3, E(B-V)<0.5":
                   (allgc["score_lpv"] >= 3) & (allgc["ebv"] < 0.5)}.items():
        dd = allgc[m]
        def b_feh(x):
            X = np.column_stack([np.ones(len(x)), x["feh"] + 1, x["M_RP"] + 3,
                                 np.log10(np.clip(x["a_dom"], 0.005, None)) + 1.3])
            return fit(X, x["lsp_any"].astype(float))[0]
        b0 = b_feh(dd)
        cl = dd["cluster"].unique()
        bs = np.array([b_feh(pd.concat([dd[dd["cluster"] == c] for c in rng.choice(cl, len(cl))]))
                       for _ in range(400)])
        for i, t in enumerate(["const", "feh+1", "M_RP+3", "log_a_dom+1.3"]):
            rows.append(dict(cut=cut, term=t, beta=b0[i], se_cluster_boot=bs[:, i].std(),
                             z_boot=b0[i] / bs[:, i].std(), n_star=len(dd), n_lsp=int(dd["lsp_any"].sum()),
                             n_cluster=len(cl)))
    r2 = pd.DataFrame(rows)
    r2.to_csv(OUT / "gc_lsp_feh_allclusters.csv", index=False)
    print(r2.round(3).to_string(index=False))


if __name__ == "__main__" and "--robust" in sys.argv:
    robustness()
