"""Stage 3, step 7 (post hoc): beta and LSP-amplitude slope in fine bins of
dK = M_Ks - M_K^TRGB([M/H]), with and without Miras (dominant G semi-amplitude
>= 0.4 mag), with the mid-IR colour W1-W3 as a dust covariate.
Why: in step 6 the near (<6 kpc) AGB stars gave a positive beta that vanished
once Miras were removed (Miras hide the LSP as dominant period and are more
common among metal-richer near-disc AGB stars).
-> results/stage3_agb/beta_profile.csv, fig_beta_profile.png
"""
from pathlib import Path
import importlib.util
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402
spec = importlib.util.spec_from_file_location("m", ROOT / "scripts/stage3_agb/05_agb_beta.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
EDGES = [-3.0, -1.5, -0.9, -0.3, 0.3, 0.9, 1.5, 2.5]


def main():
    s = pd.read_parquet(ROOT / "data/stage3_stars.parquet")
    rows = []
    for mh in ["mh_xgboost", "mh_gspspec_strict"]:
        d = m.table(s, mh)
        d["wk"] = d.w1mpro - d.w3mpro
        d = d[np.isfinite(d.wk)]
        for sel in ["all", "noMira"]:
            dsel = d if sel == "all" else d[d.a_dom < 0.4]
            for lo, hi in zip(EDGES[:-1], EDGES[1:]):
                dd = dsel[(dsel.dK >= lo) & (dsel.dK < hi)]
                if len(dd) < 150:
                    continue
                X = np.column_stack([np.ones(len(dd)), dd.mh, dd.M_Ks + 6.5, dd.G - 10,
                                     np.log10(dd.n_obs) - 2.8, dd.wk - 0.2])
                b, se = logistic_irls(X, dd.lsp_dom.astype(float))
                da = dd[dd.lsp_any & (dd.amp_lsp > 0)]
                Xa = np.column_stack([np.ones(len(da)), da.mh, da.M_Ks + 6.5])
                y = np.log10(da.amp_lsp.to_numpy())
                ba, *_ = np.linalg.lstsq(Xa, y, rcond=None)
                s2 = np.sum((y - Xa @ ba) ** 2) / (len(y) - 3)
                sea = np.sqrt(np.diag(s2 * np.linalg.inv(Xa.T @ Xa)))
                rows.append(dict(mh=mh, sel=sel, dK_lo=lo, dK_hi=hi, n=len(dd),
                                 frac=dd.lsp_dom.mean(), beta=b[1], se=se[1],
                                 amp_slope=ba[1], amp_se=sea[1], med_amp=np.median(da.amp_lsp)))
    r = pd.DataFrame(rows)
    out = ROOT / "results/stage3_agb"
    r.to_csv(out / "beta_profile.csv", index=False)
    print(r.round(3).to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    sty = {("mh_xgboost", "all"): ("#9aa7b8", "o", "XGBoost, all"),
           ("mh_xgboost", "noMira"): ("#1f4e8c", "o", "XGBoost, Miras removed"),
           ("mh_gspspec_strict", "noMira"): ("#c0562b", "s", "GSP-Spec strict, Miras removed")}
    for (mh, sel), (c, mk, lab) in sty.items():
        g = r[(r.mh == mh) & (r.sel == sel)]
        x = (g.dK_lo + g.dK_hi) / 2 + (0.06 if mh != "mh_xgboost" else 0)
        ax[0].errorbar(x, g.beta, g.se, color=c, marker=mk, capsize=2, label=lab)
        ax[1].errorbar(x, g.amp_slope, g.amp_se, color=c, marker=mk, capsize=2, label=lab)
    for a in ax:
        a.axhline(0, color="k", lw=0.6); a.axvline(0, color="k", lw=0.6, ls=":")
        a.set_xlabel("M_Ks − TRGB([M/H])   (← fainter: RGB | brighter: AGB →)")
        a.invert_xaxis()
    ax[0].set_ylabel("β = d logit P(LSP) / d[M/H]"); ax[0].legend(fontsize=8)
    ax[1].set_ylabel("d log10 A_LSP / d[M/H]")
    ax[0].set_title("LSP incidence vs metallicity"); ax[1].set_title("LSP amplitude vs metallicity")
    fig.tight_layout(); fig.savefig(out / "fig_beta_profile.png", dpi=150)


if __name__ == "__main__":
    main()
