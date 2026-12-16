"""Checks prompted by the Gemini referee report on the paper draft (gemini/logs/g_paper_referee.md).

APOGEE (same selection as scripts/stage4_apogee/03_analysis.py, PR #19):
  - RGB-only (fainter than the metallicity-dependent tip) with and without [C/O]
  - small-amplitude stars only
Globular clusters (same model as scripts/stage4_indep/06_gc_recheck.py, PR #26):
  - RUWE and cluster-centric radius cuts against crowding

Inputs: APOGEE x DR4 table (project files stage4_apogee/stage4_apogee_stars.parquet) and
results/stage2_massloss/gc_lpv_members.csv (PR #26 branch). Run:
  python paper/checks/referee_checks.py APOGEE_PARQUET GC_MEMBERS_CSV
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent


def logit_fit(X, y, ridge=1e-4):
    X = np.asarray(X, float); y = np.asarray(y, float)
    b = np.zeros(X.shape[1]); R = ridge * np.eye(X.shape[1]); R[0, 0] = 0
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        H = X.T @ (X * np.clip(mu * (1 - mu), 1e-12, None)[:, None]) + R
        st = np.linalg.solve(H, X.T @ (y - mu) - R @ b); b += st
        if np.abs(st).max() < 1e-10:
            break
    mu = 1 / (1 + np.exp(-(X @ b)))
    H = X.T @ (X * (mu * (1 - mu))[:, None]) + R
    return b, np.linalg.inv(H)


def lum_design(v, lo, hi, step):
    edges = np.arange(lo, hi + 1e-9, step)
    k = np.clip(np.digitize(v, edges), 0, len(edges))
    cats = sorted(set(k))
    return [np.ones(len(v))] + [(k == c).astype(float) for c in cats[1:]]


def fit(d, covs, y, lum, lo, hi, step):
    d = d.dropna(subset=covs + [lum])
    cols = lum_design(d[lum].to_numpy(), lo, hi, step)
    off = len(cols)
    X = np.column_stack(cols + [d[c].to_numpy(float) for c in covs])
    b, C = logit_fit(X, d[y])
    return d, {c: (b[off + i], np.sqrt(C[off + i, off + i])) for i, c in enumerate(covs)}


def apogee(path):
    s = pd.read_parquet(path)
    q = (~s.mc) & (~s.ell.astype(bool)) & (s.SNR >= 70) & ((s.ASPCAPFLAG.astype(np.int64) & (1 << 23)) == 0) \
        & s.TEFF.between(3200, 4500) & (s.LOGG < 2.0) & np.isfinite(s.FE_H) & (s.FE_H_FLAG == 0)
    carbon = ((s.C_FE - s.O_FE) > 0.2).fillna(False)
    b = s[q & ~carbon]
    plx = b[(b.parallax_over_error > 5) & (b.MKs_plx < -4.5)].copy()
    plx["CO"] = plx.C_FE - plx.O_FE
    plx["dK"] = plx.MKs_plx - (-6.92 - 0.62 * plx.FE_H)  # Ferraro+2006 tip
    rows = []

    def add(name, d, covs):
        dd, r = fit(d, covs, "lsp_dom", "MKs_plx", -9.0, -4.5, 0.25)
        row = {"test": name, "n": len(dd), "n_lsp": int(dd.lsp_dom.sum())}
        for c, (v, e) in r.items():
            row[c], row[c + "_se"] = v, e
        rows.append(row)
    co = plx[np.isfinite(plx.CO) & (plx.O_FE_FLAG == 0)]
    add("APOGEE main (reproduce -0.36)", plx, ["FE_H"])
    add("APOGEE main, stars with [C/O]", co, ["FE_H"])
    add("APOGEE main + [C/O]", co, ["FE_H", "CO"])
    rgb = plx[plx.dK > 0.1]
    rgbco = co[co.dK > 0.1]
    add("RGB only (dK>0.1)", rgb, ["FE_H"])
    add("RGB only, stars with [C/O]", rgbco, ["FE_H"])
    add("RGB only + [C/O]", rgbco, ["FE_H", "CO"])
    add("small amplitude a_dom<0.05", plx[plx.a_dom < 0.05], ["FE_H"])
    add("small amplitude a_dom<0.03", plx[plx.a_dom < 0.03], ["FE_H"])
    add("single-visit-independent: NVISITS>=3", plx[plx.NVISITS >= 3], ["FE_H"])
    r = pd.DataFrame(rows)
    print("corr([Fe/H],[C/O]) all=%.2f, RGB=%.2f" % (co[["FE_H", "CO"]].corr().iloc[0, 1], rgbco[["FE_H", "CO"]].corr().iloc[0, 1]))
    return r


def gc(path):
    d = pd.read_csv(path)
    d = d[d.member & ~d.ell & np.isfinite(d.feh) & np.isfinite(d.M_RP) & (d.M_RP < -2) & (d.score_lpv >= 3)].copy()
    rows = []

    def beta(x):
        cols = lum_design(x.M_RP.to_numpy(), -5.0, -2.0, 0.5)
        X = np.column_stack(cols + [x.feh.to_numpy(float)])
        b, C = logit_fit(X, x.lsp_dom.astype(float))
        return b[len(cols)]

    def add(name, x):
        rng = np.random.default_rng(7)
        cl = x.cluster.unique(); g = {c: x[x.cluster == c] for c in cl}
        bs = []
        for _ in range(1000):
            try:
                bs.append(beta(pd.concat([g[c] for c in rng.choice(cl, len(cl))])))
            except np.linalg.LinAlgError:
                pass
        rows.append({"test": name, "n": len(x), "n_lsp": int(x.lsp_dom.sum()), "n_cluster": len(cl),
                     "FE_H": beta(x), "FE_H_se": np.std(bs)})
    add("GC main (reproduce -1.05)", d)
    add("GC RUWE<1.4", d[d.ruwe < 1.4])
    add("GC RUWE<1.2", d[d.ruwe < 1.2])
    add("GC r>1 arcmin", d[d.r_arcmin > 1])
    add("GC r>2 arcmin", d[d.r_arcmin > 2])
    add("GC RUWE<1.4 & r>1 arcmin", d[(d.ruwe < 1.4) & (d.r_arcmin > 1)])
    return pd.DataFrame(rows)


if __name__ == "__main__":
    r = pd.concat([apogee(sys.argv[1]), gc(sys.argv[2])], ignore_index=True)
    r.to_csv(OUT / "referee_checks.csv", index=False)
    pd.set_option("display.width", 220)
    print(r.round(3).to_string())
