"""Kepler asteroseismic-mass test with Δν (pre-registered in preregistration.md).

Needs APOKASC v7.4.0 FITS at $APOKASC_FITS and data/apokasc_dr4_lpv.parquet
from scripts/stage3_pawlak/03_fetch_apokasc_lpv.py.
Writes audit/kepler_dnu/results_*.csv
"""
from pathlib import Path
import sys
import importlib.util
import numpy as np
import pandas as pd
import statsmodels.api as sm
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location("m04", ROOT / "scripts/stage3_pawlak/04_apokasc_mass.py")
m04 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m04)

NUMAX_SUN, DNU_SUN, TSUN = 3076.0, 135.146, 5772.0


def load():
    a = m04.load()                         # identical sample/L/LSP definition to the paper
    t = Table.read(m04.FITS)
    extra = t[["GAIAEDR3_SOURCE_ID", "APOKASC3_DELTA_NU", "APOKASC3_F_DELTA_NU"]].to_pandas()
    extra["source_id"] = pd.to_numeric(extra.GAIAEDR3_SOURCE_ID.str.decode("utf-8").str.strip(),
                                       errors="coerce")
    extra = extra.dropna(subset=["source_id"]).drop_duplicates("source_id")
    extra["source_id"] = extra.source_id.astype(np.int64)
    a = a.merge(extra[["source_id", "APOKASC3_DELTA_NU", "APOKASC3_F_DELTA_NU"]], on="source_id", how="left")
    T = a.DR17_TEFF_COR
    nu = a.APOKASC3_NU_MAX.where(a.APOKASC3_NU_MAX > 0)
    f = a.APOKASC3_F_DELTA_NU.where(a.APOKASC3_F_DELTA_NU > 0, 1.0)
    dnu = (a.APOKASC3_DELTA_NU / f).where(a.APOKASC3_DELTA_NU > 0)
    a["logM_seis"] = 3 * np.log10(nu / NUMAX_SUN) - 4 * np.log10(dnu / DNU_SUN) + 1.5 * np.log10(T / TSUN)
    logR = 0.5 * a.logL - 2 * np.log10(T / TSUN)
    a["logM_dnuL"] = 2 * np.log10(dnu / DNU_SUN) + 3 * logR
    a["logR_seis"] = np.log10(nu / NUMAX_SUN) - 2 * np.log10(dnu / DNU_SUN) + 0.5 * np.log10(T / TSUN)
    a["logLc"] = a.logL - 2.9
    a["logLc2"] = a.logLc**2
    return a


def vif(X):
    """X: (n,k) with intercept in column 0. VIF for columns 1..k-1."""
    out = []
    for j in range(1, X.shape[1]):
        y = X[:, j]; Z = np.delete(X, j, axis=1)
        b, *_ = np.linalg.lstsq(Z, y, rcond=None)
        r2 = 1 - ((y - Z @ b)**2).sum() / ((y - y.mean())**2).sum()
        out.append(1 / (1 - r2))
    return out


def kappa(X):
    Xs = X / np.linalg.norm(X, axis=0)
    s = np.linalg.svd(Xs, compute_uv=False)
    return s.max() / s.min()


def fit(d, terms):
    d = d.dropna(subset=terms + ["lsp"])
    d = d.loc[np.isfinite(d[terms].to_numpy(float)).all(1)]
    X = sm.add_constant(d[terms].to_numpy(float))
    y = d.lsp.astype(float).to_numpy()
    r = sm.Logit(y, X).fit(disp=0, maxiter=200)
    p = r.predict(X); w = np.sqrt(p * (1 - p))
    Xw = X * w[:, None]
    # weighted VIF: centre with weights so the intercept column is handled consistently
    cov = r.cov_params(); corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
    row = dict(n=len(d), n_lsp=int(y.sum()), kappa=kappa(X), kappa_w=kappa(Xw))
    for i, t in enumerate(terms):
        row[f"b_{t}"] = r.params[i + 1]; row[f"se_{t}"] = r.bse[i + 1]
    for t, v, vw in zip(terms, vif(X), vif(Xw)):
        row[f"vif_{t}"] = v; row[f"vifw_{t}"] = vw
    for t in terms[1:]:
        row[f"corr_mh_{t}"] = corr[1, terms.index(t) + 1]
    return row


def main():
    a = load()
    base = a[(a.logL > 2.6)]
    S = {"S1 all giants logL>2.6, with dnu": base[base.logM_seis.notna()],
         "S2 LPVs only logL>2.6, with dnu": base[base.logM_seis.notna() & base.is_lpv],
         "S0 all giants logL>2.6, original (nu_max only)": base[base.logM_sg.notna() & np.isfinite(base.logM_sg)],
         "S3 all giants logL>2.6, APOKASC3_MASS": base[base.logM_ak3.notna()]}
    print({k: (len(v), int(v.lsp.sum())) for k, v in S.items()})
    rows = []
    for sname, d in S.items():
        masses = ["logM_sg"] if sname.startswith("S0") else (["logM_ak3"] if sname.startswith("S3")
                                                             else ["logM_seis", "logM_dnuL", "logM_sg"])
        for M in masses:
            for mname, terms in [("m0", ["mh", "logLc", "logLc2"]), ("m1", ["mh", M, "logLc", "logLc2"]),
                                 ("m2", ["mh", "logLc", "logLc2", "logT"]),
                                 ("m3", ["mh", M, "logLc", "logLc2", "logT"])]:
                try:
                    r = fit(d, terms)
                except Exception as e:
                    print(sname, M, mname, "failed", e); continue
                r.update(sample=sname, mass=M if mname in ("m1", "m3") else "-", model=mname)
                rows.append(r)
    R = pd.DataFrame(rows)
    R = R.drop_duplicates(subset=["sample", "mass", "model"])
    R.to_csv(OUT / "results_models.csv", index=False)
    show = ["sample", "mass", "model", "n", "n_lsp", "b_mh", "se_mh", "vif_mh", "vifw_mh", "kappa", "kappa_w"]
    pd.set_option("display.width", 250)
    print(R[show].round(3).to_string(index=False))
    for c in ["logT", "logM_seis", "logM_sg", "logM_dnuL"]:
        if f"vif_{c}" in R:
            print(c, R[["sample", "mass", "model", f"vif_{c}", f"vifw_{c}", f"corr_mh_{c}"]].dropna().round(2).to_string(index=False))

    # correlations among regressors in S1
    d = S["S1 all giants logL>2.6, with dnu"]
    cm = d[["mh", "logT", "logL", "logM_seis", "logM_sg", "logM_dnuL", "logR_seis"]].corr()
    cm.to_csv(OUT / "results_corr.csv"); print(cm.round(2))
    # sanity: seismic radius vs Gaia-luminosity radius
    logR_L = 0.5 * d.logL - 2 * np.log10(d.DR17_TEFF_COR / TSUN)
    print("logR_seis - logR_L: median %.3f, scatter %.3f" % (np.median(d.logR_seis - logR_L),
                                                             np.std(d.logR_seis - logR_L)))
    # how much of logT is explained by mh, logM, logL (Hayashi-line degeneracy)
    for M in ["logM_seis", "logM_sg"]:
        X = sm.add_constant(d[["mh", M, "logLc", "logLc2"]].to_numpy(float))
        ok = np.isfinite(X).all(1)
        r = sm.OLS(d.logT.to_numpy()[ok], X[ok]).fit()
        print(f"logT ~ mh+{M}+logL: R2={r.rsquared:.3f}, resid sd={np.sqrt(r.scale)*np.log(10)*1e4/2.303:.4f} dex ->"
              f" {np.sqrt(r.scale)*3900*np.log(10):.0f} K; coef mh={r.params[1]:.4f}")


if __name__ == "__main__" and len(sys.argv) == 1:
    main()


def extra_checks():
    """Added after the pre-registered run (labelled exploratory in the report)."""
    a = load()
    t = Table.read(m04.FITS)
    e = t[["GAIAEDR3_SOURCE_ID", "APOKASC3_DELTA_NU_ERR", "APOKASC3_NU_MAX_ERR"]].to_pandas()
    e["source_id"] = pd.to_numeric(e.GAIAEDR3_SOURCE_ID.str.decode("utf-8").str.strip(), errors="coerce")
    a = a.merge(e.dropna(subset=["source_id"]).drop_duplicates("source_id").astype({"source_id": np.int64})
                [["source_id", "APOKASC3_DELTA_NU_ERR", "APOKASC3_NU_MAX_ERR"]], on="source_id", how="left")
    d = a[(a.logL > 2.6) & a.logM_seis.notna()].copy()
    err = np.sqrt((3 * d.APOKASC3_NU_MAX_ERR / d.APOKASC3_NU_MAX)**2 +
                  (4 * d.APOKASC3_DELTA_NU_ERR / d.APOKASC3_DELTA_NU)**2) / np.log(10)
    print(f"logM_seis: sd {d.logM_seis.std():.3f} dex, median formal error {np.nanmedian(err):.3f} dex "
          f"-> reliability ~ {1 - np.nanmedian(err)**2 / d.logM_seis.var():.2f}")
    print("median M_seis by LSP:", d.groupby("lsp").logM_seis.median().pipe(lambda s: 10**s).round(2).to_dict())
    rows = []
    for nm, terms in [("m0", ["mh", "logLc", "logLc2"]), ("m2", ["mh", "logLc", "logLc2", "logT"]),
                      ("m3", ["mh", "logM_seis", "logLc", "logLc2", "logT"])]:
        dd = d.dropna(subset=terms)
        Xc = dd[terms].to_numpy(float); Xc = (Xc - Xc.mean(0)) / Xc.std(0)
        X = np.column_stack([np.ones(len(Xc)), Xc])
        rows.append(dict(model=nm, kappa_centred=kappa(X)))
    print(pd.DataFrame(rows).round(2).to_string(index=False))
    # Teff bins: [M/H] slope within narrow Teff bins (S1)
    d["Tbin"] = pd.qcut(d.DR17_TEFF_COR, 4)
    for b, g in d.groupby("Tbin", observed=True):
        try:
            r = fit(g, ["mh", "logLc", "logLc2"])
            print(b, r["n"], r["n_lsp"], round(r["b_mh"], 2), round(r["se_mh"], 2))
        except Exception as ex:
            print(b, "fail", ex)
    # LSP vs non-LSP Teff at fixed L
    r = sm.OLS(d.logT, sm.add_constant(np.column_stack([d.mh, d.logLc, d.logLc2, d.lsp.astype(float)]))).fit()
    print("dlogT(LSP) at fixed mh,L = %.4f +- %.4f (%.0f K)" % (r.params.iloc[4], r.bse.iloc[4], r.params.iloc[4] * np.log(10) * 3900))


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "extra":
    extra_checks()
