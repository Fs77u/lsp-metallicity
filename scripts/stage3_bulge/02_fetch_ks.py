"""Bulge step 2: 2MASS J/H/Ks (via the IRSA AllWISE table, 3 arcsec nearest) for the bulge LPVs that have
XGBoost [M/H]. Same query as scripts/stage2_massloss/01b_fetch_allwise_irsa.py; the upload uses an integer
row id (string ids break the IRSA upload). Output: data/bulge_lpv_ir.parquet"""
import importlib.util, time
from pathlib import Path
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table
from concurrent.futures import ThreadPoolExecutor
ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("ir", ROOT / "scripts" / "stage2_massloss" / "01b_fetch_allwise_irsa.py")
ir = importlib.util.module_from_spec(spec); spec.loader.exec_module(ir)


def main():
    b = pd.read_parquet(ROOT / "data" / "bulge_lpv_xgb.parquet")
    b = b[b.gaia_mh_xgboost.notna()].reset_index(drop=True)
    b["source_id"] = np.arange(len(b), dtype=np.int64)
    svc = pyvo.dal.TAPService(ir.IRSA)
    cache = ROOT / "data" / "chunks_irsa_bulge"; cache.mkdir(parents=True, exist_ok=True)
    B = 3000

    def job(i):
        f = cache / f"{i}.parquet"
        if f.exists():
            return
        up = Table.from_pandas(b[["source_id", "ra", "dec"]].iloc[i:i + B])
        for k in range(5):
            try:
                t0 = time.time()
                j = svc.submit_job(ir.ADQL, uploads={"u": up}); j.run()
                j.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=1800); j.raise_if_error()
                d = j.fetch_result().to_table().to_pandas()
                dra = (d.wise_ra - d.u_ra) * np.cos(np.radians(d.u_dec))
                d["wise_sep"] = 3600 * np.hypot(dra, d.wise_dec - d.u_dec)
                d.drop(columns=["u_ra", "u_dec"]).to_parquet(f)
                print(i, len(d), f"{time.time()-t0:.0f}s", flush=True); return
            except Exception as e:
                print(i, "retry", str(e)[:100], flush=True); time.sleep(20 * (k + 1))

    with ThreadPoolExecutor(3) as ex:
        list(ex.map(job, range(0, len(b), B)))
    m = pd.concat([pd.read_parquet(f) for f in cache.glob("*.parquet")])
    m = m.sort_values("wise_sep").drop_duplicates("source_id")
    out = b.merge(m, on="source_id", how="left")
    out["source_id"] = out["id"]
    out.to_parquet(ROOT / "data" / "bulge_lpv_ir.parquet")
    print("2MASS Ks found:", out.k_m_2mass.notna().mean())


if __name__ == "__main__":
    main()
