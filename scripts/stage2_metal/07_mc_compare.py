"""Stage 2 (metallicity effect), step 7: LSP incidence, SMC vs LMC.

Independent of any individual-star metallicity: the SMC is ~0.4-0.5 dex more
metal-poor than the LMC, so the Galactic slope (beta ~ -0.6 to -0.9 /dex in
the -3.8 < M_RP < -2 band) predicts a higher LSP fraction in the SMC at the
same absolute magnitude, odds ratio ~1.3-1.5.

Same LSP criterion as stage 1 (Eq. 10 of arXiv:2310.06051, ellipsoidals
removed). Distance moduli: LMC 18.477 (Pietrzynski+2019), SMC 18.977
(Graczyk+2020). Foreground extinction A_RP: LMC 0.13, SMC 0.08 (E(B-V)=0.07,
0.04; A_RP/E(B-V) ~1.9). Selection is matched by
  * comparing in M_RP bands, cut at M_RP < -2.5 so the SMC stars stay
    brighter than RP ~ 16.6, where the DR4 LPV detection is still high;
  * a logistic model with cloud, M_RP, log n_obs and C-rich flag (no G term:
    at fixed M_RP it is collinear with the cloud flag);
  * repeating with the brightest stars only (G < 16) and a big-amplitude cut.
Writes results/stage2_metal/mc_compare.csv, mc_logit.csv, fig_mc_compare.png
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_ellipsoidal, lsp_flags  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402
from lspml.stats import logistic_irls, wilson  # noqa: E402

CLOUDS = {
    "LMC": dict(ra=80.89, dec=-69.76, r=8.0, pmra=1.85, pmdec=0.30, dm=18.477, arp=0.13),
    "SMC": dict(ra=13.19, dec=-72.83, r=4.0, pmra=0.73, pmdec=-1.23, dm=18.977, arp=0.08),
}
# The DR4 LPV sample in the Clouds is dominated by stars above the RGB tip
# (LMC median M_RP = -4.2); below M_RP ~ -3.3 the counts collapse.
BANDS = [-6.5, -5.0, -4.5, -4.1, -3.8, -3.3, -2.5]


def angsep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def load():
    df = pd.read_parquet(ROOT / "data" / "mc_lpv.parquet")
    df["cloud"] = None
    for name, c in CLOUDS.items():
        m = ((angsep(df["ra"], df["dec"], c["ra"], c["dec"]) < c["r"])
             & (np.hypot(df["pmra"] - c["pmra"], df["pmdec"] - c["pmdec"]) < 1.0)
             & ~(df["parallax_over_error"] > 5))
        df.loc[m, "cloud"] = name
    df = df[df["cloud"].notna()].reset_index(drop=True)
    P, A = g_periods_amplitudes(df)
    df["lsp_dom"], df["lsp_any"] = lsp_flags(P, A)
    dom = np.nanargmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
    df["a_dom"] = A[np.arange(len(A)), dom]
    df["ell"] = is_ellipsoidal(df["a_dom"], rv_amplitude(df))
    dm = df["cloud"].map({k: v["dm"] for k, v in CLOUDS.items()})
    arp = df["cloud"].map({k: v["arp"] for k, v in CLOUDS.items()})
    df["M_RP"] = df["phot_rp_mean_mag"] - dm - arp
    df["G"] = df["phot_g_mean_mag"]
    df["n_obs"] = df["phot_g_n_obs"]
    df["smc"] = (df["cloud"] == "SMC").astype(float)
    df["is_c"] = (df["chemical_type"].astype(str).str.strip() == "C").astype(float)
    return df[~df["ell"]]


def main():
    df = load()
    print(df["cloud"].value_counts().to_dict())
    p = ROOT / "results" / "stage2_metal"
    rows = []
    for name, sel in [("all", np.ones(len(df), bool)), ("G<16", (df["G"] < 16).to_numpy()),
                      ("big_amp", (df["a_dom"] > df["a_dom"].median()).to_numpy())]:
        d = df[sel]
        for lo, hi in zip(BANDS[:-1], BANDS[1:]):
            for cl in CLOUDS:
                dd = d[(d["cloud"] == cl) & (d["M_RP"] >= lo) & (d["M_RP"] < hi)]
                for flag in ["lsp_dom", "lsp_any"]:
                    f, a, b = wilson(dd[flag].sum(), len(dd))
                    rows.append(dict(cut=name, band=f"{lo}..{hi}", cloud=cl, flag=flag, n=len(dd),
                                     frac=f, lo68=a, hi68=b, median_nobs=dd["n_obs"].median()))
    t = pd.DataFrame(rows)
    t.to_csv(p / "mc_compare.csv", index=False)

    lrows = []
    for name, sel in [("all", np.ones(len(df), bool)), ("G<16", (df["G"] < 16).to_numpy()),
                      ("big_amp", (df["a_dom"] > df["a_dom"].median()).to_numpy()),
                      ("O-rich only", (df["is_c"] == 0).to_numpy()),
                      ("O-rich & G<16", ((df["is_c"] == 0) & (df["G"] < 16)).to_numpy())]:
        for bname, lo, hi in [("-3.8..-2.5 (just below RGB tip)", -3.8, -2.5),
                              ("-4.5..-3.8 (lower AGB)", -4.5, -3.8),
                              ("-6.5..-4.5 (upper AGB)", -6.5, -4.5), ("all < -2.5", -9, -2.5)]:
            d = df[sel & (df["M_RP"] >= lo).to_numpy() & (df["M_RP"] < hi).to_numpy() & (df["n_obs"] > 0).to_numpy()]
            # NB: no apparent-magnitude term. At fixed M_RP, G differs between
            # the Clouds by the distance-modulus offset, so G and the cloud
            # flag are collinear; depth is handled by the G<16 cut instead.
            # C-rich stars (more common in the SMC) get their own term.
            X = np.column_stack([np.ones(len(d)), d["smc"], d["M_RP"] + 3,
                                 np.log10(d["n_obs"]) - 2.8, d["is_c"]])
            if d["is_c"].std() == 0:      # O-rich-only subsets
                X = X[:, :-1]
            for flag in ["lsp_dom", "lsp_any"]:
                if d["smc"].sum() < 30 or (d["smc"] == 0).sum() < 30:
                    continue   # e.g. G<16 leaves no SMC star below the RGB tip
                b, se = logistic_irls(X, d[flag].astype(float))
                lrows.append(dict(cut=name, band=bname, flag=flag, n_lmc=int((d["smc"] == 0).sum()),
                                  n_smc=int(d["smc"].sum()), beta_smc=b[1], se=se[1], z=b[1] / se[1],
                                  odds_ratio_smc_over_lmc=np.exp(b[1])))
    lg = pd.DataFrame(lrows)
    lg.to_csv(p / "mc_logit.csv", index=False)
    print(lg.round(3).to_string(index=False))
    plot(t, p / "fig_mc_compare.png")


def plot(t, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    colors = {"LMC": "#1f77b4", "SMC": "#d62728"}
    for ax, flag in zip(axes, ["lsp_dom", "lsp_any"]):
        tt = t[(t["cut"] == "all") & (t["flag"] == flag)]
        for cl, g in tt.groupby("cloud"):
            mid = [np.mean([float(x) for x in b.rsplit("..", 1)]) for b in g["band"]]
            ax.errorbar(mid, g["frac"], yerr=[g["frac"] - g["lo68"], g["hi68"] - g["frac"]],
                        marker="o", capsize=2, color=colors[cl],
                        label=f"{cl} ([Fe/H]~{'-1.0' if cl == 'SMC' else '-0.5'})")
        ax.axvline(-3.8, color="gray", ls=":", lw=1)
        ax.text(-3.75, ax.get_ylim()[0], " RGB tip", fontsize=7, color="gray", va="bottom")
        ax.set_xlabel("M_RP (dereddened)")
        ax.set_title(flag)
        ax.invert_xaxis()
    axes[0].set_ylabel("LSP fraction")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    main()
