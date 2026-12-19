"""Fetch via chunked IN-lists (no upload). Usage: python fetch2.py GC_MEMBERS.csv H03.parquet DR19.parquet OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
gm, h03, dr19, out = sys.argv[1:5]; out = Path(out); out.mkdir(parents=True, exist_ok=True)
ids = pd.concat([pd.read_csv(gm).source_id, pd.read_parquet(h03).source_id, pd.read_parquet(dr19).sid]).dropna().astype(np.int64).unique()
URL = "https://gea.esac.esa.int/tap-server/tap/sync"
Q = {"lpv_bands": "SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_bp_amplitude, model_rp_amplitude, model_rv_amplitude, model_rv_frequency FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})",
     "dr3_phot": "SELECT source_id, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, phot_g_n_obs, parallax FROM gaiadr3.gaia_source WHERE source_id IN ({})",
     "tmass": "SELECT n.source_id, t.ks_m, t.ks_msigcom, t.ph_qual FROM gaiadr3.tmass_psc_xsc_best_neighbour AS n JOIN gaiadr3.tmass_psc_xsc_join AS j ON j.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid JOIN gaiadr1.tmass_original_valid AS t ON t.designation=j.original_psc_source_id WHERE n.source_id IN ({})"}
def run(args):
    name, chunk = args
    for k in range(4):
        try:
            r = requests.post(URL, timeout=180, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q[name].format(",".join(map(str, chunk)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            print("retry", name, str(e)[:150], flush=True); time.sleep(3 * (k + 1))
    return None
for name in Q:
    chunks = [(name, ids[i:i + 400]) for i in range(0, len(ids), 400)]
    with ThreadPoolExecutor(4) as ex: parts = list(ex.map(run, chunks))
    bad = sum(p is None for p in parts); D = pd.concat([p for p in parts if p is not None])
    D.to_parquet(out / f"{name}.parquet"); print(name, len(D), "failed chunks", bad, flush=True)
