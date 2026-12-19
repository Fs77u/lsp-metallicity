"""GALAH DR4 main star table rows for GC member source_ids and OC LPVs (datacentral TAP). Usage: python fetch_galah_gc.py OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
import common as c
out = Path(sys.argv[1])
ids = np.unique(np.concatenate([pd.read_csv(c.REPO / "results/stage2_massloss/gc_lpv_members.csv").source_id.astype(np.int64),
                                 pd.read_csv(c.REPO / "results/stage5_oc/members.csv").source_id.astype(np.int64)]))
Q = ("SELECT gaiadr3_source_id, sobject_id, fe_h, e_fe_h, flag_fe_h, flag_sp, teff, logg, snr_px_ccd3 FROM galah_dr4.mainstartable "
     "WHERE gaiadr3_source_id IN ({})")
parts = []
for i in range(0, len(ids), 300):
    for k in range(4):
        try:
            r = requests.post("https://datacentral.org.au/vo/tap/sync", timeout=180,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ids[i:i + 300])))))
            r.raise_for_status(); parts.append(pd.read_csv(io.StringIO(r.text))); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:150], flush=True); time.sleep(3 * (k + 1))
D = pd.concat(parts); D.to_parquet(out / "galah_gc_oc.parquet"); print(len(D), "rows", (D.flag_fe_h == 0).sum(), "flag_fe_h==0")
