"""Stage 2 / mass loss, step 1b: AllWISE (+2MASS) photometry from IRSA.

Positional upload cross-match (3 arcsec, nearest kept) of the DR4 LPV sample
against IRSA's allwise_p3as_psd, which also carries the associated 2MASS
J, H, Ks. Joining the AllWISE table inside the Gaia archive is too slow for
the anonymous 60 s limit (see 01_fetch_lpv_wise.py).

Usage:  python scripts/stage2_massloss/01b_fetch_allwise_irsa.py
Input:  data/dr4_lpv_3kpc_base.parquet
Output: data/dr4_lpv_3kpc_ir.parquet (base + AllWISE columns)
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
SELECT u.source_id, a.designation AS allwise_name, a.ra AS wise_ra, a.dec AS wise_dec,
       a.w1mpro, a.w1sigmpro, a.w2mpro, a.w2sigmpro,
       a.w3mpro, a.w3sigmpro, a.w4mpro, a.w4sigmpro,
       a.w1sat, a.w2sat, a.w3sat, a.w4sat,
       a.cc_flags, a.ext_flg, a.var_flg, a.ph_qual AS wise_ph_qual,
       a.j_m_2mass, a.h_m_2mass, a.k_m_2mass, u.ra AS u_ra, u.dec AS u_dec
FROM TAP_UPLOAD.u AS u, allwise_p3as_psd AS a
WHERE CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', u.ra, u.dec, {RADIUS_DEG})) = 1
"""


def main():
    base = pd.read_parquet(ROOT / "data" / "dr4_lpv_3kpc_base.parquet")
    svc = pyvo.dal.TAPService(IRSA)
    cache = ROOT / "data" / "chunks_irsa"
    cache.mkdir(parents=True, exist_ok=True)
    parts = []
    for i in range(0, len(base), BATCH):
        f = cache / f"{i}.parquet"
        if f.exists():
            parts.append(pd.read_parquet(f))
            continue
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
            except Exception as e:  # network hiccups through the proxy
                print(f"  retry {k}: {str(e)[:120]}")
                time.sleep(20 * (k + 1))
        else:
            raise RuntimeError(f"batch {i} failed")
        # IRSA rejects DISTANCE()/JOIN ON with uploads: separation computed here
        dra = (d["wise_ra"] - d["u_ra"]) * np.cos(np.radians(d["u_dec"]))
        d["wise_sep"] = 3600 * np.hypot(dra, d["wise_dec"] - d["u_dec"])
        d = d.drop(columns=["u_ra", "u_dec"])
        print(f"batch {i}: {len(d)} matches in {time.time() - t0:.0f}s")
        d.to_parquet(f)
        parts.append(d)
    m = pd.concat(parts, ignore_index=True)
    for c in m.columns:
        if m[c].dtype == object:
            m[c] = m[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    m = m.sort_values("wise_sep").drop_duplicates("source_id")
    out = base.merge(m, on="source_id", how="left")
    # sanity: agreement with the Gaia DR3 best-neighbour designation
    if "allwise_designation" in out:
        a = out["allwise_designation"].astype(str).str.replace("J", "", regex=False).str.strip()
        b = out["allwise_name"].astype(str).str.replace("J", "", regex=False).str.strip()
        both = out["allwise_designation"].notna() & out["allwise_name"].notna()
        print(f"AllWISE match: {out['allwise_name'].notna().mean():.3f}; "
              f"same as Gaia DR3 best neighbour: {(a[both] == b[both]).mean():.3f} of {both.sum()}")
    dst = ROOT / "data" / "dr4_lpv_3kpc_ir.parquet"
    out.to_parquet(dst)
    print(f"wrote {dst}: {len(out)} rows")


if __name__ == "__main__":
    main()
