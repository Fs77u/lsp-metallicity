"""Stage 5 OC, test BA (docs/stage5_oc_prereg.md, addendum 2): APOGEE [Fe/H] of LSP vs non-LSP LPVs within globular clusters.

Inputs: data/oc5/gc_lpv_members.csv, data/apogee/allStarLite.fits (APOGEE DR17 allStarLite).
Output: results/stage5_oc/gc_apogee.json, results/stage5_oc/gc_apogee_stars.csv
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import lum_dummies  # noqa: E402

COLS = ["APOGEE_ID", "GAIAEDR3_SOURCE_ID", "RA", "DEC", "SNR", "EXTRATARG", "ASPCAPFLAG", "TEFF", "LOGG", "FE_H", "FE_H_FLAG",
        "M_H", "VHELIO_AVG", "GAIAEDR3_PMRA", "GAIAEDR3_PMDEC"]


def load_allstar(path):
    with fits.open(path, memmap=True) as h:
        d = h[1].data
        out = {}
        for c in COLS:
            v = np.asarray(d[c])
            out[c] = v.astype(str) if v.dtype.kind in "SU" else v.astype(v.dtype.newbyteorder("="))
    a = pd.DataFrame(out)
    bad = np.array([(int(f) >> 23) & 1 for f in a.ASPCAPFLAG])  # STAR_BAD is bit 23
    a["star_bad"] = bad.astype(bool)
    return a


def fe_fit(d, extra=(), y="FE_H"):
    X, _ = lum_dummies(d.M_RP, lo=-5.0, hi=-2.0, step=0.5)
    cl = sorted(d.cluster.unique())
    F = np.column_stack([(d.cluster == c).to_numpy(float) for c in cl[1:]]) if len(cl) > 1 else np.zeros((len(d), 0))
    X = np.column_stack([X, F] + [d[c].to_numpy(float) for c in extra] + [d.lsp_dom.to_numpy(float)])
    b, *_ = np.linalg.lstsq(X, d[y].to_numpy(float), rcond=None)
    return b[-1]


def run(d, extra=(), y="FE_H", n=2000, seed=9):
    inf = d.groupby("cluster").lsp_dom.agg(lambda v: v.nunique() == 2)
    d = d[d.cluster.isin(inf[inf].index)]
    if d.cluster.nunique() < 3:
        return dict(n=len(d), n_cl=int(d.cluster.nunique()), delta=None, sigma=None, verdict="no data")
    rng = np.random.default_rng(seed)
    cls = d.cluster.unique()
    g = {c: d[d.cluster == c] for c in cls}
    bs = [fe_fit(pd.concat([g[c].assign(cluster=f"{c}#{i}") for i, c in enumerate(rng.choice(cls, len(cls)))],
                           ignore_index=True), extra, y) for _ in range(n)]
    est, s = fe_fit(d, extra, y), float(np.std(bs))
    v = "pass" if est - 1.64 * s > -0.04 else ("fail" if est + 1.64 * s < 0 and abs(est + 0.04) < 2 * s else "grey")
    return dict(delta=float(est), sigma=s, n=len(d), n_lsp=int(d.lsp_dom.sum()), n_cl=int(d.cluster.nunique()), verdict=v)


def main():
    ROOT_D = ROOT / "data"
    a = load_allstar(ROOT_D / "apogee" / "allStarLite.fits")
    q = a[np.isfinite(a.FE_H) & (a.FE_H_FLAG == 0) & ~a.star_bad & (a.SNR > 50)].copy()
    q["main"] = (q.EXTRATARG.astype(int) & 16) == 0
    q = q.sort_values(["main", "SNR"], ascending=False).drop_duplicates("GAIAEDR3_SOURCE_ID")
    g = pd.read_csv(ROOT_D / "oc5" / "gc_lpv_members.csv")
    g = g[g.member & (g.score_lpv >= 3) & ~g.ell & (g.M_RP < -2) & np.isfinite(g.feh) & np.isfinite(g.M_RP)]
    d = g.merge(q, left_on="source_id", right_on="GAIAEDR3_SOURCE_ID")
    print("GC LPV members with APOGEE:", len(d), "in", d.cluster.nunique(), "clusters; LSP", int(d.lsp_dom.sum()))
    res = {"main": run(d), "+TEFF": run(d, extra=("TEFF",)), "feh_gt_-1.5": run(d[d.feh > -1.5]),
           "M_H": run(d[np.isfinite(d.M_H)], y="M_H"), "SNR>100": run(d[d.SNR > 100])}

    # descriptive: offset from non-variable APOGEE members of the same cluster
    lpv_ids = set(pd.read_csv(ROOT_D / "oc5" / "gc_lpv_members.csv").source_id)
    cl = g.drop_duplicates("cluster").set_index("cluster")
    rows = []
    for c, r in cl.iterrows():
        dra = (q.RA - r.ra_c) * np.cos(np.radians(r.dec_c))
        rr = np.hypot(dra, q.DEC - r.dec_c) * 60
        m = q[(rr < r.rmax) & (np.abs(q.VHELIO_AVG - r.vlos) < 3 * r.sigma + 5)
              & (np.hypot(q.GAIAEDR3_PMRA - r.pmra_c, q.GAIAEDR3_PMDEC - r.pmdec_c) < 1) & ~q.GAIAEDR3_SOURCE_ID.isin(lpv_ids)]
        if len(m) >= 5:
            rows.append(dict(cluster=c, ref_feh=float(m.FE_H.median()), n_ref=len(m)))
    ref = pd.DataFrame(rows)
    if len(ref):
        dd = d.merge(ref, on="cluster")
        dd["delta_ref"] = dd.FE_H - dd.ref_feh
        res["vs_nonvariable_members"] = dict(n=len(dd), n_cl=int(dd.cluster.nunique()),
            mean_lsp=float(dd.loc[dd.lsp_dom, "delta_ref"].mean()), sem_lsp=float(dd.loc[dd.lsp_dom, "delta_ref"].std() / np.sqrt(dd.lsp_dom.sum())),
            mean_non=float(dd.loc[~dd.lsp_dom, "delta_ref"].mean()), sem_non=float(dd.loc[~dd.lsp_dom, "delta_ref"].std() / np.sqrt((~dd.lsp_dom).sum())))
    d[["cluster", "source_id", "APOGEE_ID", "feh", "FE_H", "M_H", "TEFF", "SNR", "M_RP", "lsp_dom", "a_dom"]].to_csv(
        ROOT / "results" / "stage5_oc" / "gc_apogee_stars.csv", index=False)
    print(json.dumps(res, indent=1))
    json.dump(res, open(ROOT / "results" / "stage5_oc" / "gc_apogee.json", "w"), indent=1)


if __name__ == "__main__":
    main()
