"""Stage 5 OC, step 1: DR4 LPVs among UCC open-cluster members, and XP (XGBoost) metallicities of the other members.

Inputs (not in the repo; see docs/stage5_oc_prereg.md): UCC members + cluster table converted to parquet,
data/oc5/ucc_members.parquet and data/oc5/ucc_clusters.parquet (github.com/ucc23/UCC, assets/members/*.csv.gz,
assets/clusters_26061511.csv.gz).
Outputs: data/oc5/lpv.parquet (DR4 LPV rows of candidate members), data/oc5/xgb.parquet (XGBoost + DR3 variability
flag for all probs>=0.5 members of clusters that host at least one LPV candidate).
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

D = ROOT / "data" / "oc5"
LPV = """SELECT lpv.source_id, lpv.score_lpv, lpv.model_phot_frequency, lpv.model_g_amplitude, lpv.model_rv_amplitude,
 gs.parallax, gs.parallax_error, gs.pmra, gs.pmdec, gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.ruwe
FROM gaiadr4.vari_long_period_variable AS lpv JOIN gaiadr4.gaia_source AS gs ON gs.source_id=lpv.source_id
WHERE lpv.source_id IN ({ids})"""
XGB = """SELECT g.source_id, g.phot_variable_flag, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost
FROM gaiadr3.gaia_source AS g LEFT OUTER JOIN external.xgboost_table1 AS x ON x.source_id=g.source_id
WHERE g.source_id IN ({ids})"""


def chunked(q, ids, tag, n=800, workers=6):
    cache = D / f"chunks_{tag}"
    cache.mkdir(parents=True, exist_ok=True)
    ids = np.sort(np.asarray(ids, dtype=np.int64))
    parts = [ids[i:i + n] for i in range(0, len(ids), n)]

    def one(k):
        f = cache / f"{k:05d}.parquet"
        if not f.exists():
            for _ in range(4):
                try:
                    run(q.format(ids=",".join(map(str, parts[k]))), sync=True).to_pandas().to_parquet(f)
                    break
                except Exception as e:  # noqa: BLE001
                    print(tag, k, str(e)[:100], flush=True)
        return pd.read_parquet(f) if f.exists() else None

    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(one, range(len(parts))))
    miss = sum(r is None for r in res)
    print(f"{tag}: {len(parts)} chunks, {miss} missing", flush=True)
    return pd.concat([r for r in res if r is not None], ignore_index=True)


def main():
    m = pd.read_parquet(D / "ucc_members.parquet")
    c = pd.read_parquet(D / "ucc_clusters.parquet")[["fnames", "dist_plx_pc"]]
    m = m.merge(c, left_on="name", right_on="fnames", how="left")
    mg = m.Gmag - 5 * np.log10(m.dist_plx_pc / 10)
    cand = m[(m.probs >= 0.3) & (mg < 2.5) & ((m["BP-RP"] > 1.2) | m["BP-RP"].isna())]
    print("candidate members", len(cand), "in", cand.name.nunique(), "clusters", flush=True)
    lpv = chunked(LPV, cand.Source.unique(), "lpv")
    lpv.to_parquet(D / "lpv.parquet")
    hosts = set(cand[cand.Source.isin(lpv.source_id)].name)
    print("LPV rows", len(lpv), "host clusters", len(hosts), flush=True)
    mem = m[m.name.isin(hosts) & (m.probs >= 0.5)]
    xgb = chunked(XGB, mem.Source.unique(), "xgb")
    xgb.to_parquet(D / "xgb.parquet")
    print("xgb rows", len(xgb), "with mh", int(xgb.mh_xgboost.notna().sum()))
    # validation set: members of the OCCAM DR17 clusters (APOGEE cluster [Fe/H])
    occ = occam_names(D / "occam_cluster-DR17.fits", pd.read_parquet(D / "ucc_clusters.parquet"))
    memo = m[m.name.isin(set(occ.name)) & (m.probs >= 0.5) & ~m.Source.isin(xgb.source_id)]
    xo = chunked(XGB, memo.Source.unique(), "xgb_occam")
    pd.concat([xgb, xo], ignore_index=True).drop_duplicates("source_id").to_parquet(D / "xgb.parquet")
    print("xgb rows incl. OCCAM clusters", len(xgb) + len(xo))


def occam_names(fits, ucc):
    """OCCAM DR17 clusters with the UCC member-file name (first token of fnames)."""
    from astropy.table import Table
    o = Table.read(fits).to_pandas()
    o["key"] = o.NAME.str.decode("ascii").str.strip().str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
    tok = ucc.assign(tok=ucc.fnames.str.split(";"), name=ucc.fnames.str.split(";").str[0]).explode("tok")
    return o.merge(tok[["tok", "name"]], left_on="key", right_on="tok")


if __name__ == "__main__":
    main()
