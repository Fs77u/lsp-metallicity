"""Stage 5 OC, exploratory (not pre-registered): does the XP metallicity of globular-cluster LPVs fall with amplitude
within a cluster? In the field, d[M/H]/dlogA = -0.149 (LSP stars, LSP amplitude) and -0.106 (non-LSP, pulsation amplitude);
within a cluster the true metallicity is fixed, so any slope there is a measurement bias.
Model: mh_xgboost ~ M_RP bins + cluster fixed effects + log10(a_dom), separately for LSP and non-LSP stars; cluster bootstrap.
Output: results/stage5_oc/gc_amplitude.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import lum_dummies  # noqa: E402

D = ROOT / "data" / "oc5"


def slope(d):
    X, _ = lum_dummies(d.M_RP, lo=-5.0, hi=-2.0, step=0.5)
    cl = sorted(d.cluster.unique())
    F = np.column_stack([(d.cluster == c).to_numpy(float) for c in cl[1:]]) if len(cl) > 1 else np.zeros((len(d), 0))
    X = np.column_stack([X, F, np.log10(d.a_dom.to_numpy(float))])
    b, *_ = np.linalg.lstsq(X, d.mh_xgboost.to_numpy(float), rcond=None)
    return b[-1]


def run(d, n=2000, seed=3):
    k = d.groupby("cluster").size()
    d = d[d.cluster.isin(k[k >= 2].index)]
    rng = np.random.default_rng(seed)
    cls = d.cluster.unique()
    g = {c: d[d.cluster == c] for c in cls}
    bs = [slope(pd.concat([g[c].assign(cluster=f"{c}#{i}") for i, c in enumerate(rng.choice(cls, len(cls)))], ignore_index=True))
          for _ in range(n)]
    return dict(slope=float(slope(d)), sigma=float(np.std(bs)), n=len(d), n_cl=int(d.cluster.nunique()))


def main():
    g = pd.read_csv(D / "gc_lpv_members.csv")
    g = g[g.member & (g.score_lpv >= 3) & ~g.ell & (g.M_RP < -2) & np.isfinite(g.feh) & (g.a_dom > 0)]
    d = g.merge(pd.read_parquet(D / "gc_xgb.parquet"), on="source_id")
    d = d[np.isfinite(d.mh_xgboost) & np.isfinite(d.M_RP)]
    res = {"lsp": run(d[d.lsp_dom]), "non_lsp": run(d[~d.lsp_dom]),
           "lsp_feh_gt_-1.5": run(d[d.lsp_dom & (d.feh > -1.5)]), "non_lsp_feh_gt_-1.5": run(d[~d.lsp_dom & (d.feh > -1.5)]),
           "field_reference": {"lsp": -0.149, "non_lsp": -0.106}}
    print(json.dumps(res, indent=1))
    json.dump(res, open(ROOT / "results" / "stage5_oc" / "gc_amplitude.json", "w"), indent=1)


if __name__ == "__main__":
    main()
