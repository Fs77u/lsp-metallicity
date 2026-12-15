"""Bulge step 2: 2MASS J/H/Ks (via the IRSA AllWISE table, 3 arcsec nearest) for the bulge LPVs that have
XGBoost [M/H]. Reuses scripts/stage2_massloss/01b_fetch_allwise_irsa.py with another input/output.
Output: data/bulge_lpv_ir.parquet"""
import importlib.util
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("ir", ROOT / "scripts" / "stage2_massloss" / "01b_fetch_allwise_irsa.py")
ir = importlib.util.module_from_spec(spec); spec.loader.exec_module(ir)


def main():
    b = pd.read_parquet(ROOT / "data" / "bulge_lpv_xgb.parquet")
    b = b[b.gaia_mh_xgboost.notna()].copy()
    b["source_id"] = b["id"]
    base = ROOT / "data" / "dr4_lpv_3kpc_base.parquet"
    keep = base.read_bytes() if base.exists() else None
    b[["source_id", "ra", "dec"]].to_parquet(base)
    old_cache = ROOT / "data" / "chunks_irsa"
    tmp = ROOT / "data" / "chunks_irsa_mw"
    if old_cache.exists() and not tmp.exists():
        old_cache.rename(tmp)
    try:
        ir.main()
        (ROOT / "data" / "dr4_lpv_3kpc_ir.parquet").rename(ROOT / "data" / "bulge_lpv_ir.parquet")
    finally:
        if keep is not None:
            base.write_bytes(keep)
        (ROOT / "data" / "chunks_irsa").rename(ROOT / "data" / "chunks_irsa_bulge")
        if tmp.exists():
            tmp.rename(old_cache)


if __name__ == "__main__":
    main()
