"""Pick host stars for the injection test and build the merged sample table.

Merged table (data/selection_sample.parquet): step-1 sample (score_lpv>=3,
3 kpc) + XGBoost [M/H] + vari_summary, with the LSP flags of the main
analysis (Eq. 10 on the dominant period), ellipsoidals removed, -5<M_RP<-1.
Hosts: the stars of a first random draw (1,200 from the whole sample, whose
transit times were downloaded while [M/H] was still being fetched) that have
an XGBoost [M/H], topped up with random stars so that every [M/H] bin has at
least 250 (the metal-poor tail is otherwise thin). LSP and non-LSP alike.

Usage: python scripts/stage3_selection/01_select_hosts.py
Output: data/selection_sample.parquet, data/selection_hosts.parquet, data/selection_hosts.csv
"""
from pathlib import Path
import importlib.util
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location("tally", ROOT / "scripts" / "02_lsp_metallicity_tally.py")
tally = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tally)

MH_BINS = [-2.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.75]
N_PER_BIN = 250


def main():
    df = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc.parquet")
    prep = tally.prepare(df, "xgboost", False)
    keep = ["source_id", "model_phot_frequency", "model_reference_time"] + \
        [f"model_{b}_{q}" for b in ("g", "rp", "bp") for q in ("amplitude", "phase", "qr5_residuals")]
    S = prep.merge(df[keep], on="source_id")
    S = S[~S.ell & np.isfinite(S.mh) & (S.M_RP > -5) & (S.M_RP < -1)].copy()
    S["a_lsp_dom"] = np.where(S.lsp_dom, S.a_dom, np.nan)
    S.to_parquet(ROOT / "data" / "selection_sample.parquet")
    print("sample", len(S), "LSP frac", S.lsp_dom.mean().round(3))
    S["mhbin"] = pd.cut(S.mh, MH_BINS)
    rng = np.random.default_rng(20261215)
    first = set(pd.read_csv(ROOT / "data" / "hosts_random.csv").source_id)
    H = []
    for b, g in S.groupby("mhbin", observed=True):
        a = g[g.source_id.isin(first)]
        rest = g[~g.source_id.isin(first)]
        add = rest.iloc[rng.permutation(len(rest))[:max(0, N_PER_BIN - len(a))]]
        H += [a, add]
        print(b, len(g), "first draw", len(a), "added", len(add))
    H = pd.concat(H).drop(columns="mhbin")
    H.to_parquet(ROOT / "data" / "selection_hosts.parquet")
    H[["source_id"]].to_csv(ROOT / "data" / "selection_hosts.csv", index=False)
    print("hosts", len(H), "of which LSP", int(H.lsp_dom.sum()))


if __name__ == "__main__":
    main()
