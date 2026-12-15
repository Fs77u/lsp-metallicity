"""Stage 4 C2, step 3: LSP rate in thin disk / thick disk / halo (docs/preregistration_c2_disk_halo.md).
Writes results/stage4_disk_halo/tests_gaia.csv, tests_apogee.csv, rates_gaia.csv"""
from pathlib import Path
import sys
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "stage4_disk_halo"; OUT.mkdir(parents=True, exist_ok=True)
AKS_A0 = 0.078


def logit(X, y, ridge=1e-6):
    X = np.asarray(X, float); y = np.asarray(y, float); b = np.zeros(X.shape[1])
    R = ridge * np.eye(X.shape[1]); R[0, 0] = 0
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b))); w = np.clip(mu * (1 - mu), 1e-12, None)
        st = np.linalg.solve(X.T @ (X * w[:, None]) + R, X.T @ (y - mu) - R @ b); b += st
        if np.abs(st).max() < 1e-9:
            break
    mu = 1 / (1 + np.exp(-(X @ b)))
    return b, np.linalg.inv(X.T @ (X * (mu * (1 - mu))[:, None]) + R)


def fit(d, covs, lum, y="lsp_dom", extra=None, edges=None):
    d = d.dropna(subset=[c for c in covs if isinstance(c, str)] + [lum])
    if edges is None:
        edges = np.arange(-9.0, -3.0 + 1e-9, 0.25)
    k = np.digitize(d[lum], edges); cats = sorted(set(k))
    cols = [np.ones(len(d))] + [(k == c).astype(float) for c in cats[1:]]
    off = len(cols)
    names = list(covs)
    X = np.column_stack(cols + [d[c].to_numpy(float) for c in covs] + (extra(d) if extra else []))
    b, C = logit(X, d[y])
    r = {"n": len(d), "n_lsp": int(d[y].sum()), "frac": d[y].mean()}
    for i, c in enumerate(names):
        r[c] = b[off + i]; r[c + "_se"] = np.sqrt(C[off + i, off + i])
    return r


def gaia_table(poe=5):
    s = pd.read_parquet(ROOT / "data" / "stage4_dh_gaia.parquet")
    d = s[~s.ell.astype(bool) & ~s.bulge.astype(bool) & (s.parallax_over_error > poe) & s.has_rv].copy()
    d["mh"] = d.mh_xgboost
    d["M_Ks"] = d.k_m_2mass - AKS_A0 * d.A0_map.fillna(0) + 5 * np.log10(d.parallax / 100)
    d["dK"] = d.M_Ks - (-6.92 - 0.62 * d.mh)
    d["G"] = d.phot_g_mean_mag - 10; d["lnobs"] = np.log10(d.phot_g_n_obs) - 2.8
    for p in ["thick", "halo", "mixed"]:
        d[p] = (d.pop_kin == p).astype(float)
    d["lzmax"] = np.log10(d.zmax.clip(0.05, 50)); d["vpec100"] = d.v_pec / 100
    d["Rg"] = d.R_gal - 8; d["absz"] = d.z_gal.abs()
    ok = np.isfinite(d[["mh", "M_Ks", "G", "lnobs"]]).all(axis=1) & (d.M_Ks < -3.0)
    return d[ok]


def main():
    rows = []
    def add(name, d, covs, **kw):
        r = fit(d, covs, **kw); r["model"] = name; rows.append(r); return r
    base = ["G", "lnobs"]
    for poe in [5, 10]:
        d = gaia_table(poe); tag = f"poe{poe} "
        add(tag + "T0 pooled", d, ["mh"] + base, lum="M_Ks")
        add(tag + "T1 +pop dummies", d, ["mh", "thick", "halo", "mixed"] + base, lum="M_Ks")
        for p in ["thin", "thick", "halo"]:
            add(tag + f"T2 within {p}", d[d.pop_kin == p], ["mh"] + base, lum="M_Ks")
        if poe == 5:
            add(tag + "T1 no-mh (pop only)", d, ["thick", "halo", "mixed"] + base, lum="M_Ks")
            add(tag + "T3 +zmax,ecc", d, ["mh", "lzmax", "ecc"] + base, lum="M_Ks")
            add(tag + "T3 +vpec", d, ["mh", "vpec100"] + base, lum="M_Ks")
            add(tag + "T3 +R,|z|", d, ["mh", "Rg", "absz"] + base, lum="M_Ks")
            add(tag + "T3 +all", d, ["mh", "thick", "halo", "mixed", "lzmax", "ecc", "Rg", "absz"] + base, lum="M_Ks")
            add(tag + "lsp_any +pop", d, ["mh", "thick", "halo", "mixed"] + base, lum="M_Ks", y="lsp_any")
            for bn, m in {"AGB dK<-0.3": d.dK < -0.3, "tip |dK|<0.3": d.dK.abs() <= 0.3,
                          "upperRGB 0.3<dK<2": d.dK.between(0.3, 2)}.items():
                add(tag + f"band {bn} pooled", d[m], ["mh"] + base, lum="M_Ks")
                add(tag + f"band {bn} +pop", d[m], ["mh", "thick", "halo", "mixed"] + base, lum="M_Ks")
                add(tag + f"band {bn} thin", d[m & (d.pop_kin == 'thin')], ["mh"] + base, lum="M_Ks")
            # thin disk restricted to low zmax (cleanest young disk)
            add(tag + "T2 thin & zmax<0.5", d[(d.pop_kin == "thin") & (d.zmax < 0.5)], ["mh"] + base, lum="M_Ks")
            # same metallicity window for all populations
            w = d[d.mh.between(-1.2, -0.4)]
            add(tag + "T1 window -1.2..-0.4 +pop", w, ["mh", "thick", "halo", "mixed"] + base, lum="M_Ks")
            # high-confidence classes (poe>10) and retrograde (unambiguous halo) stars
            c = d[(((d.pop_kin == "thin") & (d.TD_D < 0.05)) | ((d.pop_kin == "thick") & (d.TD_D > 20) & (d.TD_H > 20))
                   | ((d.pop_kin == "halo") & (d.TD_H < 0.05))) & (d.parallax_over_error > 10)]
            add(tag + "T4 confident pop only", c, ["thick", "halo"] + base, lum="M_Ks")
            add(tag + "T4 confident +mh", c, ["mh", "thick", "halo"] + base, lum="M_Ks")
            d10 = d[d.parallax_over_error > 10].assign(retro=lambda x: (x.vphi < 0).astype(float))
            add(tag + "T4 retrograde only (poe10)", d10, ["retro"] + base, lum="M_Ks")
            add(tag + "T4 retrograde +mh (poe10)", d10, ["mh", "retro"] + base, lum="M_Ks")
            rates = (d.assign(mhb=pd.cut(d.mh, [-3, -1.5, -1.0, -0.7, -0.4, -0.1, 1]))
                     .groupby(["pop_kin", "mhb"], observed=True)
                     .agg(n=("lsp_dom", "size"), lsp=("lsp_dom", "mean"), MKs=("M_Ks", "median"),
                          zmax=("zmax", "median"), R=("R_gal", "median")).reset_index())
            rates.to_csv(OUT / "rates_gaia.csv", index=False)
    r = pd.DataFrame(rows); r.to_csv(OUT / "tests_gaia.csv", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30)
    cols = ["model", "n", "n_lsp", "frac"] + [c for k in ["mh", "thick", "halo", "mixed", "retro", "lzmax", "ecc", "vpec100", "Rg", "absz"]
                                              for c in (k, k + "_se") if c in r]
    print(r[cols].round(3).to_string(index=False))
    print(rates.round(3).to_string(index=False))
    apogee()


def apogee():
    s = pd.read_parquet(ROOT / "data" / "stage4_dh_apogee.parquet")
    q = (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
        & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0) \
        & ~((s.C_FE - s.O_FE) > 0.2).fillna(False) & (s.MKs_plx < -4.5)
    d = s[q & (s.MG_FE_FLAG == 0) & np.isfinite(s.MG_FE)].copy()
    d["hia"] = (d.MG_FE > 0.20 - 0.05 * (d.FE_H + 0.5)).astype(float)
    for p in ["thick", "halo", "mixed"]:
        d[p] = (d.pop_kin == p).astype(float)
    d["lzmax"] = np.log10(d.zmax.clip(0.05, 50))
    d["lage"] = np.log10(d.nn_age_lowess_correct.clip(0.5, 14))
    E = np.arange(-9.0, -4.5 + 1e-9, 0.25)
    rows = []
    def add(name, dd, covs):
        r = fit(dd, covs, lum="MKs_plx", edges=E); r["model"] = name; rows.append(r)
    ov = d[d.FE_H.between(-1.0, -0.3)]
    add("A0 pooled FE_H", d, ["FE_H"])
    add("A1 +high-alpha (all FeH>-1.2)", d[d.FE_H > -1.2], ["FE_H", "hia"])
    add("A1 overlap -1..-0.3 +high-alpha", ov, ["FE_H", "hia"])
    add("A2 low-alpha only", d[(d.hia == 0) & (d.FE_H > -1.0)], ["FE_H"])
    add("A2 high-alpha only", d[(d.hia == 1) & (d.FE_H > -1.2)], ["FE_H"])
    add("A3 +kin pop", d[d.has_rv], ["FE_H", "thick", "halo", "mixed"])
    add("A3 kin thin only", d[d.pop_kin == "thin"], ["FE_H"])
    add("A3 +high-alpha +kin pop", d[d.has_rv & (d.FE_H > -1.2)], ["FE_H", "hia", "thick", "halo", "mixed"])
    add("A3 +zmax", d[d.has_rv], ["FE_H", "lzmax"])
    add("A4 +astroNN age", d, ["FE_H", "lage"])
    r = pd.DataFrame(rows); r.to_csv(OUT / "tests_apogee.csv", index=False)
    cols = ["model", "n", "n_lsp", "frac"] + [c for k in ["FE_H", "hia", "thick", "halo", "mixed", "lzmax", "lage"]
                                              for c in (k, k + "_se") if c in r]
    print(r[cols].round(3).to_string(index=False))
    print(ov.groupby("hia").agg(n=("lsp_dom", "size"), lsp=("lsp_dom", "mean"), fe=("FE_H", "median"),
                                age=("nn_age_lowess_correct", "median"), zmax=("zmax", "median")).round(3))
    print(pd.crosstab(d.hia, d.pop_kin))


if __name__ == "__main__":
    main()
