"""Gaia DR4 GSP-Spec (ap_rvs) and GSP-Phot (ap_xp) metallicities for all source_ids in lpv_bands + oc. Usage: python fetch_dr4ap.py OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
out = Path(sys.argv[1])
ids = np.unique(np.concatenate([pd.read_parquet(out / f).source_id.astype(np.int64) for f in ("lpv_bands.parquet", "oc_lpv_bands.parquet", "apogee_lpv_bands.parquet")]))
Q = {"dr4_rvs": "SELECT source_id, mh_gspspec, feh_gspspec, flags_gspspec, mh_gspspec_epoch_std, mh_gspspec_epoch_ntransits, teff_gspspec, logg_gspspec FROM gaiadr4.ap_rvs WHERE source_id IN ({})",
     "dr4_xp": "SELECT source_id, mh_gspphot, teff_gspphot, logg_gspphot FROM gaiadr4.ap_xp WHERE source_id IN ({})"}
def run(a):
    name, ch = a
    for k in range(4):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=240, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q[name].format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text), dtype={"flags_gspspec": str})
        except Exception as e:  # noqa: BLE001
            print("retry", name, str(e)[:150], flush=True); time.sleep(3 * (k + 1))
for name in Q:
    with ThreadPoolExecutor(4) as ex: parts = list(ex.map(run, [(name, ids[i:i + 400]) for i in range(0, len(ids), 400)]))
    D = pd.concat([p for p in parts if p is not None]); D.to_parquet(out / f"{name}.parquet"); print(name, len(D), "failed", sum(p is None for p in parts), flush=True)
