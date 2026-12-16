"""Stage 5 OC, test BG (docs/stage5_oc_prereg.md addendum): XP metallicity of LSP vs non-LSP LPVs within globular clusters.

Input: data/oc5/gc_lpv_members.csv (= results/stage2_massloss/gc_lpv_members.csv of PR #5/#26).
Model: mh_own ~ luminosity bins (M_RP, 0.5 mag) + cluster fixed effects + LSP flag; cluster bootstrap.
Output: results/stage5_oc/gc_bias.json, data/oc5/gc_xgb.parquet
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import lum_dummies  # noqa: E402
from lspml.tap import run  # noqa: E402

D = ROOT / "data" / "oc5"
OUT = ROOT / "results" / "stage5_oc"


def fetch(ids):
    f = D / "gc_xgb.parquet"
    if f.exists():
        return pd.read_parquet(f)
    parts = [ids[i:i + 800] for i in range(0, len(ids), 800)]
    out = [run(f"SELECT source_id, mh_xgboost, teff_xgboost FROM external.xgboost_table1 WHERE source_id IN ({','.join(map(str, p))})",
               sync=True).to_pandas() for p in parts]
    x = pd.concat(out, ignore_index=True)
    x.to_parquet(f)
    return x


def delta(d):
    X, off = lum_dummies(d.M_RP, lo=-5.0, hi=-2.0, step=0.5)
    cl = sorted(d.cluster.unique())
    F = np.column_stack([(d.cluster == c).to_numpy(float) for c in cl[1:]]) if len(cl) > 1 else np.zeros((len(d), 0))
    X = np.column_stack([X, F, d.lsp_dom.to_numpy(float)])
    b, *_ = np.linalg.lstsq(X, d.mh_xgboost.to_numpy(float), rcond=None)
    return b[-1]


def boot(d, n=2000, seed=5):
    rng = np.random.default_rng(seed)
    cls = d.cluster.unique()
    g = {c: d[d.cluster == c] for c in cls}
    out = []
    for _ in range(n):
        pick = rng.choice(cls, len(cls))
        # relabel duplicates so that repeated clusters get their own fixed effect
        bb = pd.concat([g[c].assign(cluster=f"{c}#{k}") for k, c in enumerate(pick)], ignore_index=True)
        if bb.lsp_dom.nunique() == 2:
            out.append(delta(bb))
    return np.array(out)


def summarise(d):
    # clusters that contain both LSP and non-LSP stars carry the information
    inf = d.groupby("cluster").lsp_dom.agg(lambda v: v.nunique() == 2)
    d = d[d.cluster.isin(inf[inf].index)]
    est = delta(d)
    s = boot(d).std()
    v = "pass" if est - 1.64 * s > -0.04 else ("fail" if est + 1.64 * s < 0 and abs(est + 0.04) < 2 * s else "grey")
    return dict(delta=float(est), sigma=float(s), n=len(d), n_lsp=int(d.lsp_dom.sum()), n_cl=int(d.cluster.nunique()), verdict=v)


def main():
    g = pd.read_csv(D / "gc_lpv_members.csv")
    g = g[g.member & (g.score_lpv >= 3) & ~g.ell & (g.M_RP < -2)]
    x = fetch(g.source_id.unique())
    d = g.merge(x, on="source_id")
    d = d[np.isfinite(d.mh_xgboost) & np.isfinite(d.feh) & np.isfinite(d.M_RP)].copy()
    res = {"all": summarise(d), "feh_gt_-1.5": summarise(d[d.feh > -1.5]),
           "feh_le_-1.5": summarise(d[d.feh <= -1.5]),
           "xgb_vs_harris": dict(r=float(np.corrcoef(d.feh, d.mh_xgboost)[0, 1]),
                                 slope=float(np.polyfit(d.feh, d.mh_xgboost, 1)[0]), n=len(d))}
    print(json.dumps(res, indent=1))
    json.dump(res, open(OUT / "gc_bias.json", "w"), indent=1)


if __name__ == "__main__":
    main()
