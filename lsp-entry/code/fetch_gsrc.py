"""Gaia DR4 gaia_source photometric summary for every GALAH bright cool giant (catalogue-independent).
Usage: python fetch_gsrc.py galah_raw.parquet OUT.parquet"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
g = pd.read_parquet(sys.argv[1])
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
ids = np.unique(g.gaiadr3_source_id[q].astype(np.int64))
Q = ("SELECT source_id, ra, dec, phot_g_mean_mag, phot_g_mean_flux, phot_g_mean_flux_error, phot_g_mean_flux_over_error, phot_g_n_obs, "
     "phot_variable_flag, phot_variable_score, phot_variable_best_class, bp_rp FROM gaiadr4.gaia_source WHERE source_id IN ({})")
def one(ch):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
    raise RuntimeError("failed")
with ThreadPoolExecutor(4) as ex:
    res = list(ex.map(one, np.array_split(ids, len(ids) // 400 + 1)))
L = pd.concat(res, ignore_index=True); L.to_parquet(sys.argv[2]); print(len(ids), "ids", len(L), "rows")
