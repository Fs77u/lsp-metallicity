"""Stage 5 OC, addendum 3 (exploratory): are BG/BA robust to the AGB/RGB mix?
Variants with finer luminosity bins, temperature (and log g) covariates, and splits at the RGB tip (M_RP = -4.1).
Also reports the temperature difference of LSP vs non-LSP stars at fixed cluster and luminosity.
Output: results/stage5_oc/agb_rgb.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import lum_dummies  # noqa: E402

D = ROOT / "data" / "oc5"


def fit(d, y, extra=(), step=0.5, target="lsp_dom"):
    X, _ = lum_dummies(d.M_RP, lo=-6.0, hi=-2.0, step=step)
    cl = sorted(d.cluster.unique())
    F = np.column_stack([(d.cluster == c).to_numpy(float) for c in cl[1:]]) if len(cl) > 1 else np.zeros((len(d), 0))
    X = np.column_stack([X, F] + [d[c].to_numpy(float) for c in extra] + [d[target].to_numpy(float)])
    b, *_ = np.linalg.lstsq(X, d[y].to_numpy(float), rcond=None)
    return b[-1]


def run(d, y, extra=(), step=0.5, n=1000, seed=4):
    d = d.dropna(subset=[y, *extra])
    inf = d.groupby("cluster").lsp_dom.agg(lambda v: v.nunique() == 2)
    d = d[d.cluster.isin(inf[inf].index)]
    if d.cluster.nunique() < 3:
        return np.nan, np.nan, len(d), d.cluster.nunique()
    rng = np.random.default_rng(seed)
    cls = d.cluster.unique()
    g = {c: d[d.cluster == c] for c in cls}
    bs = [fit(pd.concat([g[c].assign(cluster=f"{c}#{i}") for i, c in enumerate(rng.choice(cls, len(cls)))], ignore_index=True),
              y, extra, step) for _ in range(n)]
    return fit(d, y, extra, step), float(np.std(bs)), len(d), d.cluster.nunique()


def main():
    g = pd.read_csv(D / "gc_lpv_members.csv")
    g = g[g.member & (g.score_lpv >= 3) & ~g.ell & (g.M_RP < -2) & np.isfinite(g.feh) & np.isfinite(g.M_RP)]
    xp = g.merge(pd.read_parquet(D / "gc_xgb.parquet"), on="source_id")
    xp = xp[np.isfinite(xp.mh_xgboost)]
    ap = pd.read_csv(ROOT / "results" / "stage5_oc" / "gc_apogee_stars.csv")
    from astropy.io import fits  # LOGG is not in the saved table
    import importlib.util
    sp = importlib.util.spec_from_file_location("ba", Path(__file__).resolve().parent / "06_gc_apogee.py")
    ba = importlib.util.module_from_spec(sp); sp.loader.exec_module(ba)
    a = ba.load_allstar(ROOT / "data" / "apogee" / "allStarLite.fits")[["GAIAEDR3_SOURCE_ID", "LOGG"]].drop_duplicates("GAIAEDR3_SOURCE_ID")
    ap = ap.merge(a, left_on="source_id", right_on="GAIAEDR3_SOURCE_ID", how="left")
    rows = []
    for lab, d, y, t, extra_g in (("XP", xp, "mh_xgboost", "teff_xgboost", ()), ("APOGEE", ap, "FE_H", "TEFF", ("LOGG",))):
        var = [("main (0.5 mag bins)", d, (), 0.5), ("0.25 mag bins", d, (), 0.25), ("+ Teff", d, (t,), 0.5),
               ("brighter than tip (M_RP<-4.1)", d[d.M_RP < -4.1], (), 0.5), ("fainter than tip", d[d.M_RP >= -4.1], (), 0.5)]
        if extra_g:
            var.insert(3, ("+ Teff + log g", d, (t, *extra_g), 0.5))
        for name, dd, ex, st in var:
            e, s, n, k = run(dd, y, ex, st)
            rows.append(dict(scale=lab, variant=name, delta=e, sigma=s, n=n, n_cl=k))
        e, s, n, k = run(d, t)  # Teff difference LSP - non-LSP at fixed cluster & luminosity
        rows.append(dict(scale=lab, variant="Teff difference (K), LSP - non-LSP", delta=e, sigma=s, n=n, n_cl=k))
    r = pd.DataFrame(rows)
    r.to_csv(ROOT / "results" / "stage5_oc" / "agb_rgb.csv", index=False)
    print(r.round(3).to_string())


if __name__ == "__main__":
    main()
