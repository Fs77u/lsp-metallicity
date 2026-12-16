"""Stage 4 (APOGEE), step 3: tests 1 and 2 of docs/preregistration_p9_apogee.md."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "stage4_apogee"
OUT.mkdir(parents=True, exist_ok=True)


def logit_fit(X, y, ridge=1e-4):
    X = np.asarray(X, float); y = np.asarray(y, float)
    b = np.zeros(X.shape[1])
    R = ridge * np.eye(X.shape[1]); R[0, 0] = 0
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        w = np.clip(mu * (1 - mu), 1e-12, None)
        H = X.T @ (X * w[:, None]) + R
        st = np.linalg.solve(H, X.T @ (y - mu) - R @ b)
        b += st
        if np.abs(st).max() < 1e-10:
            break
    mu = 1 / (1 + np.exp(-(X @ b)))
    H = X.T @ (X * (mu * (1 - mu))[:, None]) + R
    return b, np.linalg.inv(H)


def design(d, lum, covs):
    edges = np.arange(-9.0, -4.5 + 1e-9, 0.25)
    k = np.clip(np.digitize(d[lum], edges), 0, len(edges))  # 0 = brighter than -9
    cats = sorted(set(k))
    cols = [np.ones(len(d))] + [(k == c).astype(float) for c in cats[1:]]
    X = np.column_stack(cols + [d[c].to_numpy(float) for c in covs])
    return X, len(cols)


def fit(d, covs, y="lsp_dom", lum="MKs_plx"):
    d = d.dropna(subset=covs + [lum])
    X, off = design(d, lum, covs)
    b, C = logit_fit(X, d[y])
    res = {"n": len(d), "n_lsp": int(d[y].sum())}
    for i, c in enumerate(covs):
        res[c] = b[off + i]; res[c + "_se"] = np.sqrt(C[off + i, off + i])
    if "O_FE" in covs and "MG_FE" in covs:
        i, j = off + covs.index("O_FE"), off + covs.index("MG_FE")
        res["Delta"] = b[i] - b[j]
        res["Delta_se"] = np.sqrt(C[i, i] + C[j, j] - 2 * C[i, j])
    return res


def base(s):
    q = (~s.mc) & (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
        & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
    carbon = (s.C_FE - s.O_FE) > 0.2
    return s[q & ~carbon.fillna(False)].copy()


def main():
    s = pd.read_parquet(ROOT / "data" / "stage4_apogee_stars.parquet")
    b = base(s)
    plx = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)]
    nn = b[(b.nn_dist_error / b.nn_dist < 0.2) & (b.MKs_nn < -4.5)]
    el = lambda d: d[(d.O_FE_FLAG == 0) & (d.MG_FE_FLAG == 0) & np.isfinite(d.O_FE) & np.isfinite(d.MG_FE)]
    rows = []
    def add(name, d, covs, **kw):
        r = fit(d, covs, **kw); r["model"] = name; rows.append(r); return r
    # Test 1
    add("T1 main FE_H", plx, ["FE_H"])
    add("T1 same stars XGBoost", plx.dropna(subset=["mh_xgboost"]), ["mh_xgboost"])
    add("T1 same stars FE_H (xgb subset)", plx.dropna(subset=["mh_xgboost"]), ["FE_H"])
    add("T1 M_H", plx, ["M_H"])
    add("T1 lsp_any", plx, ["FE_H"], y="lsp_any")
    add("T1 tip band", plx[plx.MKs_plx.between(-7.5, -5.5)], ["FE_H"])
    add("T1 astroNN dist", nn, ["FE_H"], lum="MKs_nn")
    add("T1 +JK", plx, ["FE_H", "JK"])
    add("T1 +TEFF", plx.assign(T3=plx.TEFF / 1000), ["FE_H", "T3"])
    # Test 2
    e = el(plx)
    add("T2 main", e, ["FE_H", "O_FE", "MG_FE"])
    add("T2 O only", e, ["FE_H", "O_FE"])
    add("T2 alpha_M", e.dropna(subset=["ALPHA_M"]), ["FE_H", "ALPHA_M"])
    add("T2 MgSi", e.dropna(subset=["SI_FE"]).assign(MGSI=lambda d: (d.MG_FE + d.SI_FE) / 2), ["FE_H", "O_FE", "MGSI"])
    add("T2 lsp_any", e, ["FE_H", "O_FE", "MG_FE"], y="lsp_any")
    add("T2 +age", e.dropna(subset=["nn_age_lowess_correct"]).assign(AGE=lambda d: np.log10(d.nn_age_lowess_correct)),
        ["FE_H", "O_FE", "MG_FE", "AGE"])
    add("T2 tip band", e[e.MKs_plx.between(-7.5, -5.5)], ["FE_H", "O_FE", "MG_FE"])
    add("T2 astroNN dist", el(nn), ["FE_H", "O_FE", "MG_FE"], lum="MKs_nn")
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250)
    print(r[[c for c in ["model", "n", "n_lsp", "FE_H", "FE_H_se", "mh_xgboost", "mh_xgboost_se", "M_H", "M_H_se",
                         "O_FE", "O_FE_se", "MG_FE", "MG_FE_se", "Delta", "Delta_se"] if c in r]].round(3).to_string())
    # scale comparison
    x = plx.dropna(subset=["mh_xgboost"])
    dlt = x.mh_xgboost - x.FE_H
    print("XGB-APOGEE: median %.3f, MAD-sd %.3f, r=%.2f, n=%d" % (dlt.median(), 1.4826 * (dlt - dlt.median()).abs().median(),
          np.corrcoef(x.mh_xgboost, x.FE_H)[0, 1], len(x)))
    for lo, hi in [(0, 1.1), (1.1, 1.3), (1.3, 1.6), (1.6, 9)]:
        k = x[x.JK.between(lo, hi)]; dd = k.mh_xgboost - k.FE_H
        print(f"  J-K {lo}-{hi}: n={len(k)} median diff {dd.median():.3f}")
    # O measurement check: LSP vs non-LSP at fixed FE_H/TEFF
    print(e.groupby("lsp_dom")[["ASPCAP_CHI2", "O_FE_ERR", "TEFF", "FE_H", "O_FE", "MG_FE"]].median())


if __name__ == "__main__":
    main()
