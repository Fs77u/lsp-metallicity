"""Stage 3, step 5: LSP-[M/H] slope on the AGB with extinction-corrected Ks
luminosities (pre-registered in docs/stage3_agb_prereg.md).

Writes results/stage3_agb/beta_bands.csv, amp_bands.csv, amp_threshold.csv,
counts.csv and fig_beta_bands.png
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.stats import logistic_irls  # noqa: E402

OUT = ROOT / "results" / "stage3_agb"
AKS_A0 = 0.078          # Wang & Chen 2019; systematic check 0.114
MARGIN = 0.3


def trgb_k(mh):
    return -6.92 - 0.62 * mh   # Ferraro+2006, 2MASS K


def table(s, mhcol, poe=5, aks=AKS_A0, bulge=False, corr=True):
    d = s[~s["mc"] & ~s["ell"] & (s["parallax_over_error"] > poe)].copy()
    if not bulge:
        d = d[~d["bulge"]]
    d["mh"] = d[mhcol]
    a0 = d["A0_map"].fillna(0) if corr else 0.0
    d["M_Ks"] = d["k_m_2mass"] - aks * a0 + 5 * np.log10(d["parallax"] / 100)
    d["dK"] = d["M_Ks"] - trgb_k(d["mh"])      # <0: brighter than the RGB tip
    d["G"] = d["phot_g_mean_mag"]; d["n_obs"] = d["phot_g_n_obs"]
    ok = np.isfinite(d[["mh", "M_Ks", "G", "n_obs"]]).all(axis=1) & (d["n_obs"] > 0)
    return d[ok]


def bands(d):
    return {"AGB  dK<-0.3": d["dK"] < -MARGIN,
            "tip |dK|<=0.3": d["dK"].abs() <= MARGIN,
            "upperRGB 0.3<dK<2": (d["dK"] > MARGIN) & (d["dK"] < 2),
            "oldAGB M_RP<-3.8": d["M_RP"] < -3.8,
            "oldUpper -3.8..-2": (d["M_RP"] >= -3.8) & (d["M_RP"] < -2)}


def fit(dd, flag="lsp_dom", lum="M_Ks"):
    X = np.column_stack([np.ones(len(dd)), dd["mh"], dd[lum] + 6.5, dd["G"] - 10,
                         np.log10(dd["n_obs"]) - 2.8])
    b, se = logistic_irls(X, dd[flag].astype(float))
    return b[1], se[1]


def ols_amp(da):
    X = np.column_stack([np.ones(len(da)), da["mh"], da["M_Ks"] + 6.5])
    y = np.log10(da["amp_lsp"].to_numpy())
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    s2 = np.sum((y - X @ beta) ** 2) / (len(y) - 3)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    return beta[1], se[1]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s = pd.read_parquet(ROOT / "data" / "stage3_stars.parquet")
    variants = {"main": {}, "poe3": dict(poe=3), "aks0.114": dict(aks=0.114),
                "no_ext_corr": dict(corr=False), "with_bulge": dict(bulge=True)}
    rows, arows, trows = [], [], []
    for mhcol in ["mh_xgboost", "mh_gspspec_strict"]:
        for vname, kw in variants.items():
            if mhcol != "mh_xgboost" and vname not in ("main",):
                continue
            d = table(s, mhcol, **kw)
            for bname, m in bands(d).items():
                dd = d[m]
                if len(dd) < 40 or dd["lsp_dom"].sum() < 5:
                    continue
                lum = "M_RP" if bname.startswith("old") else "M_Ks"
                for flag in ["lsp_dom", "lsp_any"]:
                    b, se = fit(dd, flag, lum)
                    rows.append(dict(mh=mhcol, variant=vname, band=bname, flag=flag, n=len(dd),
                                     frac=dd[flag].mean(), beta=b, se=se, z=b / se,
                                     med_mh=dd["mh"].median(), med_dist=dd["dist_pc"].median()))
                da = dd[dd["lsp_any"] & (dd["amp_lsp"] > 0)]
                if len(da) > 20:
                    b, se = ols_amp(da)
                    arows.append(dict(mh=mhcol, variant=vname, band=bname, n=len(da),
                                      dlog10A_dmh=b, se=se, med_amp=da["amp_lsp"].median()))
                # amplitude-threshold test (P2-like) on the main variant
                if vname == "main" and not bname.startswith("tip"):
                    det = dd.loc[dd["lsp_any"], "amp_lsp"].dropna()
                    for q in [0, 25, 50, 75]:
                        thr = 0 if q == 0 else np.percentile(det, q)
                        ddt = dd.assign(lsp_thr=dd["lsp_any"] & (dd["amp_lsp"] >= thr))
                        if ddt["lsp_thr"].sum() < 10:
                            continue
                        b, se = fit(ddt, "lsp_thr", lum)
                        trows.append(dict(mh=mhcol, band=bname, q=q, thr=thr, n=len(ddt),
                                          n_lsp=int(ddt["lsp_thr"].sum()), beta=b, se=se))
    a = pd.DataFrame(rows); a.to_csv(OUT / "beta_bands.csv", index=False)
    b = pd.DataFrame(arows); b.to_csv(OUT / "amp_bands.csv", index=False)
    c = pd.DataFrame(trows); c.to_csv(OUT / "amp_threshold.csv", index=False)
    pd.set_option("display.width", 200)
    print(a[a.flag == "lsp_dom"].round(3).to_string(index=False))
    print(b.round(3).to_string(index=False))
    print(c.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
