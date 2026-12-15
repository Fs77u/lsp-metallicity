"""Asteroseismic-mass check, step 2: does low [M/H] still raise the LSP rate at
fixed mass?

Stars: APOKASC catalogue v7.4.0 (Kepler field, APOGEE DR17). The final
APOKASC-3 seismic masses (APOKASC3_MASS) stop at nu_max ~ 1.5 uHz
(log L ~ 2.5), which is fainter than where the LSP-metallicity effect lives
(M_RP < -2). Only 53 of them are Gaia DR4 LPVs and 4 have an LSP -> no test.
We therefore also use APOKASC3_NU_MAX, which exists down to ~0.1 uHz
(category 'LowNmax', no published mass), and form a scaling-relation mass with
a Gaia luminosity:
    M/Msun = (nu_max/3090 uHz) * (L/Lsun) * (Teff/5772)^-3.5
L from 2MASS K, Gaia EDR3 parallax and BC_K(Teff) (linear approximation,
BC_K = 2.4 + 8.3e-4 (4000 - Teff), good to ~0.1 mag for 3400-4300 K).
This 'seismic+Gaia' mass is rough for luminous giants (the nu_max scaling is
not calibrated there), so it is used as a ranking variable.

LSP flag: Gaia DR4 LPV (any score) with a period passing FPR Eq. 10 (lsp_any).
Model: logit P(LSP) = a + b_mh [M/H]_APOGEE + b_M log M + c1 log L + c2 log L^2.
Side outputs: [O/Fe] at fixed [M/H]; DR3 GSP-Phot / XGBoost / GSP-Spec vs APOGEE
for the LPVs that are in our wide sample (metallicity-scale check).
Output: results/stage3_pawlak/apokasc_*.csv
"""
from pathlib import Path
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.criteria import is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes  # noqa: E402

FITS = os.environ.get("APOKASC_FITS", str(Path.home() / "ext/apokasc/apokasc.fits"))
OUT = ROOT / "results" / "stage3_pawlak"
COLS = ["GAIAEDR3_SOURCE_ID", "APOKASC3_MASS", "APOKASC3_NU_MAX", "APOKASC3_CAT_TAB",
        "APOKASC3_EVSTATE", "DR17_M_H_COR", "DR17_ALP_M_COR", "DR17_O_FE", "DR17_TEFF_COR",
        "GAIAEDR3_PARALLAX", "GAIAEDR3_PARALLAX_ERROR", "K_MAG_2M"]


def load():
    t = Table.read(FITS)
    a = t[COLS].to_pandas()
    for c in ["GAIAEDR3_SOURCE_ID", "APOKASC3_CAT_TAB", "APOKASC3_EVSTATE"]:
        a[c] = a[c].str.decode("utf-8").str.strip()
    a["source_id"] = pd.to_numeric(a.GAIAEDR3_SOURCE_ID, errors="coerce")
    a = a[a.source_id.notna() & (a.DR17_M_H_COR > -5) & (a.DR17_TEFF_COR > 0)].copy()
    a["source_id"] = a.source_id.astype(np.int64)
    a["mh"] = a.DR17_M_H_COR
    T = a.DR17_TEFF_COR
    plx = a.GAIAEDR3_PARALLAX
    good_plx = (plx > 0) & (plx / a.GAIAEDR3_PARALLAX_ERROR > 5) & (a.K_MAG_2M > 0)
    MK = a.K_MAG_2M + 5 * np.log10(plx / 1000) + 5
    bck = 2.4 + 8.3e-4 * (4000 - T)
    a["logL"] = np.where(good_plx, -0.4 * (MK + bck - 4.74), np.nan)
    nu = a.APOKASC3_NU_MAX.where(a.APOKASC3_NU_MAX > 0)
    a["logM_sg"] = np.log10(nu / 3090) + a.logL - 3.5 * np.log10(T / 5772)
    a["logM_ak3"] = np.log10(a.APOKASC3_MASS.where(a.APOKASC3_MASS > 0))
    lpv = pd.read_parquet(ROOT / "data" / "apokasc_dr4_lpv.parquet")
    P, A = g_periods_amplitudes(lpv)
    lpv["lsp_any"] = is_lsp_period(P, A).any(1)
    a = a.merge(lpv[["source_id", "score_lpv", "lsp_any"]], on="source_id", how="left")
    a["is_lpv"] = a.score_lpv.notna()
    a["lsp"] = a.lsp_any.fillna(False).astype(bool)
    a["logL2"] = a.logL**2
    a["logT"] = np.log10(a.DR17_TEFF_COR)
    return a


def fit(d, terms):
    d = d.dropna(subset=terms)
    X = sm.add_constant(d[terms].to_numpy(float))
    r = sm.Logit(d.lsp.astype(float).to_numpy(), X).fit(disp=0)
    return {t: (r.params[i + 1], r.bse[i + 1]) for i, t in enumerate(terms)}, len(d), int(d.lsp.sum())


def main():
    a = load()
    print(f"APOKASC with APOGEE [M/H]: {len(a)}; DR4 LPV {a.is_lpv.sum()}, LSP {a.lsp.sum()}; "
          f"final APOKASC-3 mass & LSP: {(a.logM_ak3.notna() & a.lsp).sum()}; "
          f"nu_max & L & LSP: {(a.logM_sg.notna() & a.lsp).sum()}")
    rows = []
    samples = {
        "all giants logL>2.6 (non-LPV = no LSP)": a[(a.logL > 2.6)],
        "LPVs only, logL>2.6": a[a.is_lpv & (a.logL > 2.6)],
        "all giants logL 2.6-3.4": a[(a.logL > 2.6) & (a.logL < 3.4)],
    }
    # logT matters: M_sg contains Teff^-3.5 and, at fixed L, low-[M/H] giants are hotter,
    # so without logT the 'mass' term partly stands in for Teff.
    models = [["mh", "logL", "logL2"], ["mh", "logM_sg", "logL", "logL2"], ["logM_sg", "logL", "logL2"],
              ["mh", "logL", "logL2", "logT"], ["mh", "logM_sg", "logL", "logL2", "logT"],
              ["mh", "DR17_O_FE", "logM_sg", "logL", "logL2", "logT"]]
    for name, d in samples.items():
        d = d[d.logM_sg.notna() & np.isfinite(d.logM_sg)]
        for model in models:
            dd = d[d.DR17_O_FE > -5] if "DR17_O_FE" in model else d
            try:
                r, n, nl = fit(dd, model)
            except Exception as e:
                print(name, model, "fit failed:", e)
                continue
            row = dict(sample=name, model="+".join(model), n=n, n_lsp=nl)
            for k in ["mh", "logM_sg", "logT", "DR17_O_FE"]:
                row[f"b_{k}"], row[f"se_{k}"] = r.get(k, (np.nan, np.nan))
            rows.append(row)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "apokasc_logit.csv", index=False)
    pd.set_option("display.width", 250)
    print(r.round(3).to_string(index=False))

    d = a[(a.logL > 2.6) & a.logM_sg.notna()].copy()
    d["Mbin"] = pd.qcut(d.logM_sg, 3, labels=["light", "mid", "heavy"])
    d["Zbin"] = pd.cut(d.mh, [-3, -0.3, 0.0, 1], labels=["[M/H]<-0.3", "-0.3..0", ">0"])
    tab = d.groupby(["Mbin", "Zbin"], observed=True).agg(
        n=("lsp", "size"), n_lsp=("lsp", "sum"), frac=("lsp", "mean"),
        logL=("logL", "median"), M_sg=("logM_sg", lambda x: 10**np.median(x)))
    tab.to_csv(OUT / "apokasc_bins.csv")
    print(tab.round(3).to_string())

    # metallicity-scale check against APOGEE for LPVs in the wide sample
    p = pd.read_parquet(ROOT / "data" / "pawlak_dr3.parquet")[["source_id", "mh_gspphot_dr3",
                                                              "mh_gspspec_dr3", "flags_gspspec_dr3"]]
    s = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet")[
        ["source_id", "mh_xgboost", "mh_gspspec_strict", "lsp_dom"]]
    x = a[a.is_lpv].merge(p, on="source_id").merge(s, on="source_id")
    rows = []
    for c in ["mh_gspphot_dr3", "mh_gspspec_dr3", "mh_gspspec_strict", "mh_xgboost"]:
        v = x[np.isfinite(x[c])]
        if len(v) < 10:
            continue
        sl = np.polyfit(v.mh, v[c], 1)[0]
        rows.append(dict(scale=c, n=len(v), r=np.corrcoef(v.mh, v[c])[0, 1], slope_vs_apogee=sl,
                         lsp_offset=(v[c] - v.mh)[v.lsp_dom].mean() - (v[c] - v.mh)[~v.lsp_dom].mean(),
                         n_lsp=int(v.lsp_dom.sum())))
    q = pd.DataFrame(rows)
    q.to_csv(OUT / "apokasc_scale_check.csv", index=False)
    print(q.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
