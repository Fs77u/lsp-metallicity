"""What beta would detection alone produce?

Null hypothesis: at fixed M_RP, every star has the same chance of hosting an
LSP and the same LSP amplitude distribution, whatever its [M/H]. Then the
only [M/H] dependence of the LSP flag comes from how easily it is detected
(G, number of epochs, pulsation amplitude/period that compete for
"dominant", and any direct [M/H] term of the completeness model).
Expected flag probability of star i: f0(bin) * mean_{A in pool(bin)} C_i(A),
Completeness fitted on all hosts or on non-LSP hosts only (LSP hosts keep
some LSP-like leftover in their red noise, which competes with the injection).
pool = detected LSP amplitudes in its M_RP bin (all [M/H] together; using
detected amplitudes slightly over-weights large ones, which only makes the
null detection bias smaller), f0 chosen so the bin's total matches.
beta_null = slope of logit(expected) on [M/H] at fixed M_RP bin, same fit as
05_analyze.beta_fit. Compared with the observed beta.

Usage: python scripts/stage3_selection/06_null_forward.py INJ.csv [INJ2.csv ...]
Output: results/stage3_selection/beta_null_detection.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("an", ROOT / "scripts" / "stage3_selection" / "05_analyze.py")
an = importlib.util.module_from_spec(spec)
spec.loader.exec_module(an)


def main():
    S = pd.read_parquet(ROOT / "data" / "selection_sample.parquet")
    H = pd.read_parquet(ROOT / "data" / "selection_hosts.parquet")
    for D in (S, H):
        D["a_puls"], D["p_main"] = an.host_covariates(D)
    hcols = ["source_id", "mh", "M_RP", "G", "n_obs", "a_puls", "p_main", "lsp_dom", "lsp_any"]
    S["lb"] = pd.cut(S.M_RP, an.MRP_BINS).cat.codes
    rows = []
    rng = np.random.default_rng(3)
    for f in sys.argv[1:]:
        I = pd.read_csv(f).merge(H[hcols], on="source_id")
        I = I[I["mode"] == "inj"]
        for hosts, with_mh in (("all", True), ("all", False), ("nonLSP", True), ("nonLSP", False)):
            J = I if hosts == "all" else I[~I.lsp_any]
            b, _ = an.fit_completeness(J, with_mh)
            exp = np.zeros(len(S))
            for lb, g in S.groupby("lb"):
                pool = g.a_dom[g.lsp_dom].to_numpy()
                pool = rng.choice(pool, min(len(pool), 300), replace=False)
                idx = np.flatnonzero(S.lb.to_numpy() == lb)
                C = np.mean([an.completeness(b, S.iloc[idx], np.full(len(idx), a), with_mh) for a in pool], axis=0)
                f0 = g.lsp_dom.sum() / C.sum()
                exp[idx] = np.clip(f0 * C, 0, 0.999)
            for band, (lo, hi) in an.BANDS.items():
                m = (S.M_RP > lo) & (S.M_RP < hi)
                s = S[m]
                for what, y in (("observed", s.lsp_dom.to_numpy(float)), ("null_detection_only", exp[m.to_numpy()])):
                    g = pd.DataFrame({"lb": pd.cut(s.M_RP, an.MRP_BINS).cat.codes, "mb": pd.cut(s.mh, an.MH_BINS).cat.codes,
                                      "mh": s.mh, "y": y})
                    c = g.groupby(["lb", "mb"]).agg(N=("y", "size"), Y=("y", "mean"), mh=("mh", "mean")).reset_index()
                    c = c[(c.N >= 15) & (c.lb >= 0) & (c.mb >= 0)]
                    X = np.column_stack([(c.lb == k).to_numpy(float) for k in sorted(c.lb.unique())] + [c.mh.to_numpy()])
                    bb, se = an.wlogit(X, np.clip(c.Y.to_numpy(), 1e-4, 0.999), c.N.to_numpy(float))
                    rows.append(dict(run=Path(f).stem, hosts=hosts, completeness_with_mh=with_mh, band=band, what=what,
                                     beta=bb[-1], se=se[-1]))
                    print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(an.OUT / "beta_null_detection.csv", index=False)


if __name__ == "__main__":
    main()
