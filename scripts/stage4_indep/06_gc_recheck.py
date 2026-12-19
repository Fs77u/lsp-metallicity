"""Stage 4D, test G (docs/stage4_indep_prereg.md): LSP incidence vs cluster [Fe/H] in Galactic globular clusters.

Membership, distances and [Fe/H] exactly as scripts/stage2_massloss/04_gc_lsp.py (Vasiliev & Baumgardt 2021,
Harris 2010). Main: score_lpv >= 3, ellipsoidals removed, M_RP < -2, lsp_dom, 0.5 mag M_RP bins,
uncertainty from a cluster bootstrap (2000). Output: results/stage4_indep/gc_recheck.csv, data/wb/gc_members.parquet
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts" / "stage4_indep"))
from common import logit_fit, lum_dummies  # noqa: E402
from lspml.criteria import is_ellipsoidal, is_lsp_period  # noqa: E402
from lspml.dr4_columns import g_periods_amplitudes, rv_amplitude  # noqa: E402

spec = importlib.util.spec_from_file_location("gc4", ROOT / "scripts" / "stage2_massloss" / "04_gc_lsp.py")
gc4 = importlib.util.module_from_spec(spec)
sys.argv = [sys.argv[0], "--robust-import"]
spec.loader.exec_module(gc4)
OUT = ROOT / "results" / "stage4_indep"


def members():
    gc = gc4.read_vb().merge(gc4.read_harris_feh(), on="key", how="left")
    df = pd.read_parquet(ROOT / "data" / "gc_lpv_candidates.parquet")
    d = gc4.members(df, gc)
    d = d[d.member].copy()
    P, A = g_periods_amplitudes(d)
    m = is_lsp_period(P, A)
    dom = np.argmax(np.where(np.isfinite(A), A, -np.inf), axis=1)
    i = np.arange(len(d))
    d["a_dom"], d["p_dom"] = A[i, dom], P[i, dom]
    d["lsp_dom"], d["lsp_any"] = m[i, dom], m.any(axis=1)
    d["ell"] = is_ellipsoidal(d.a_dom, rv_amplitude(d))
    dm = 5 * np.log10(d.dist * 1000) - 5
    d["M_RP"] = d.phot_rp_mean_mag - dm - 1.83 * d.ebv.fillna(0)
    d = d[~d.ell & np.isfinite(d.feh) & np.isfinite(d.M_RP)]
    keep = ["cluster", "source_id", "score_lpv", "feh", "ebv", "dist", "M_RP", "a_dom", "p_dom", "lsp_dom", "lsp_any",
            "phot_g_mean_mag", "ra", "dec"]
    return d[keep].reset_index(drop=True)


def beta(d, flag="lsp_dom", extra=()):
    X, off = lum_dummies(d.M_RP, lo=-5.0, hi=-2.0, step=0.5)
    X = np.column_stack([X, d.feh.to_numpy(float)] + [d[c].to_numpy(float) for c in extra])
    b, C = logit_fit(X, d[flag].to_numpy(float))
    return b[off], np.sqrt(C[off, off])


def boot(d, n=2000, **kw):
    rng = np.random.default_rng(7)
    cl = d.cluster.unique()
    groups = {c: d[d.cluster == c] for c in cl}
    out = []
    for _ in range(n):
        bb = pd.concat([groups[c] for c in rng.choice(cl, len(cl))], ignore_index=True)
        try:
            out.append(beta(bb, **kw)[0])
        except np.linalg.LinAlgError:
            pass
    return np.array(out)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    d = members()
    d.to_parquet(ROOT / "data" / "wb" / "gc_members.parquet")
    bright = d[d.M_RP < -2].copy()
    bright["log_a"] = np.log10(np.clip(bright.a_dom, 0.005, None)) + 1.3
    s3 = bright[bright.score_lpv >= 3]
    rows = []

    def add(name, dd, **kw):
        b, se = beta(dd, **kw)
        bs = boot(dd, **kw)
        rows.append(dict(model=name, n=len(dd), n_lsp=int(dd[kw.get("flag", "lsp_dom")].sum()),
                         n_cluster=dd.cluster.nunique(), beta=b, se_model=se, se_boot=bs.std(),
                         z_boot=b / bs.std(), frac_boot_gt0=(bs > 0).mean(),
                         feh_lo=dd.feh.min(), feh_hi=dd.feh.max()))
        print(rows[-1], flush=True)
    add("G main (score>=3, lsp_dom)", s3)
    add("G lsp_any", s3, flag="lsp_any")
    add("G score>=2", bright[bright.score_lpv >= 2])
    add("G score>=1", bright)
    add("G E(B-V)<0.3", s3[s3.ebv < 0.3])
    add("G +log amplitude", s3, extra=("log_a",))
    add("G [Fe/H]>-1.5", s3[s3.feh > -1.5])
    add("G [Fe/H]>-1", s3[s3.feh > -1.0])
    # one cluster one vote: weighted LS of per-cluster luminosity-adjusted LSP fraction
    pc = s3.groupby("cluster").agg(n=("lsp_dom", "size"), k=("lsp_dom", "sum"), feh=("feh", "first"))
    pc = pc[pc.n >= 2]
    f = (pc.k + 0.5) / (pc.n + 1)
    lg = np.log(f / (1 - f))
    w = pc.n * f * (1 - f)
    A = np.column_stack([np.ones(len(pc)), pc.feh])
    bw = np.linalg.lstsq(A * np.sqrt(w.values)[:, None], lg.values * np.sqrt(w.values), rcond=None)[0]
    rng = np.random.default_rng(3)
    bsw = []
    for _ in range(2000):
        j = rng.integers(0, len(pc), len(pc))
        bsw.append(np.linalg.lstsq(A[j] * np.sqrt(w.values[j])[:, None], lg.values[j] * np.sqrt(w.values[j]), rcond=None)[0][1])
    rows.append(dict(model="G one cluster one vote (n>=2)", n=int(pc.n.sum()), n_lsp=int(pc.k.sum()), n_cluster=len(pc),
                     beta=bw[1], se_boot=np.std(bsw), z_boot=bw[1] / np.std(bsw), frac_boot_gt0=np.mean(np.array(bsw) > 0)))
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "gc_recheck.csv", index=False)
    pd.set_option("display.width", 250)
    print(r.round(3).to_string())
    bins = [-2.5, -1.8, -1.5, -1.2, -0.9, 0.0]  # last edge was -0.3, which dropped 7 stars (4 clusters) from the binned figure only
    t = s3.groupby(pd.cut(s3.feh, bins), observed=True).agg(n=("lsp_dom", "size"), lsp=("lsp_dom", "mean"),
                                                         ncl=("cluster", "nunique"), MRP=("M_RP", "median"))
    t.to_csv(OUT / "gc_recheck_bins.csv")
    print(t.round(3))


if __name__ == "__main__":
    main()
