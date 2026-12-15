"""Stage 3, step 2: 2MASS J/H/Ks (+AllWISE W1-W4) for the wide sample from IRSA.

Same positional upload match as stage2_massloss/01b (3 arcsec, nearest kept),
on the stars that can matter for the luminosity split: XGBoost or strict
GSP-Spec [M/H] available (filled in by 03), so input = data/stage3_targets.parquet.
Output: data/stage3_ir.parquet
"""
from pathlib import Path
import time

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
IRSA = "https://irsa.ipac.caltech.edu/TAP"
RADIUS_DEG = 3.0 / 3600
BATCH = 4000
ADQL = f"""
SELECT u.source_id, a.ra AS wise_ra, a.dec AS wise_dec,
       a.w1mpro, a.w2mpro, a.w3mpro, a.w4mpro, a.w1sat, a.w2sat, a.w3sat,
       a.cc_flags, a.ph_qual AS wise_ph_qual,
       a.j_m_2mass, a.h_m_2mass, a.k_m_2mass, u.ra AS u_ra, u.dec AS u_dec
FROM TAP_UPLOAD.u AS u, allwise_p3as_psd AS a
WHERE CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', u.ra, u.dec, {RADIUS_DEG})) = 1
"""


def main():
    base = pd.read_parquet(ROOT / "data" / "stage3_targets.parquet")
    svc = pyvo.dal.TAPService(IRSA)
    cache = ROOT / "data" / "chunks_irsa3"
    cache.mkdir(parents=True, exist_ok=True)
    parts = []
    for i in range(0, len(base), BATCH):
        f = cache / f"{i}.parquet"
        if f.exists():
            parts.append(pd.read_parquet(f)); continue
        up = Table.from_pandas(base[["source_id", "ra", "dec"]].iloc[i:i + BATCH])
        for k in range(5):
            try:
                t0 = time.time()
                job = svc.submit_job(ADQL, uploads={"u": up})
                job.run()
                job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=1800)
                job.raise_if_error()
                d = job.fetch_result().to_table().to_pandas()
                break
            except Exception as e:
                print(f"  retry {k}: {str(e)[:120]}", flush=True)
                time.sleep(20 * (k + 1))
        else:
            raise RuntimeError(f"batch {i} failed")
        dra = (d["wise_ra"] - d["u_ra"]) * np.cos(np.radians(d["u_dec"]))
        d["wise_sep"] = 3600 * np.hypot(dra, d["wise_dec"] - d["u_dec"])
        d = d.drop(columns=["u_ra", "u_dec"])
        print(f"batch {i}: {len(d)} matches in {time.time() - t0:.0f}s", flush=True)
        d.to_parquet(f); parts.append(d)
    m = pd.concat(parts, ignore_index=True)
    for c in m.columns:
        if m[c].dtype == object:
            m[c] = m[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    m = m.sort_values("wise_sep").drop_duplicates("source_id")
    m.to_parquet(ROOT / "data" / "stage3_ir.parquet")
    print(f"matched {len(m)} / {len(base)}")


if __name__ == "__main__":
    main()
