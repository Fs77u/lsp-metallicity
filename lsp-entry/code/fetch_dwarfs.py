"""PREREG5 R7: GALAH DR4 dwarfs (logg>4, 4500<=Teff<=6000) + DR4 gaia_source for a random 30,000 of them.
Usage: python fetch_dwarfs.py OUT.parquet"""
import io, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
U = "https://datacentral.org.au/vo/tap/sync"
cols = "sobject_id, gaiadr3_source_id, teff, logg, fe_h, flag_fe_h, flag_sp, snr_px_ccd3, parallax, parallax_error"
parts = []
for lo in range(4500, 6000, 250):
    q = f"SELECT {cols} FROM galah_dr4.mainstartable WHERE logg > 4.0 AND teff >= {lo} AND teff < {lo + 250} AND flag_sp = 0 AND flag_fe_h = 0 AND snr_px_ccd3 >= 30"
    r = requests.post(U, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, MAXREC=2000000), timeout=900); r.raise_for_status()
    d = pd.read_csv(io.StringIO(r.text)); print(lo, len(d), flush=True); parts.append(d)
g = pd.concat(parts); g = g[(g.gaiadr3_source_id > 0) & (g.parallax / g.parallax_error > 5)].drop_duplicates("gaiadr3_source_id")
g = g.sample(min(30000, len(g)), random_state=1); ids = g.gaiadr3_source_id.astype(np.int64).to_numpy()
Q = ("SELECT source_id, phot_g_mean_mag, phot_g_mean_flux_over_error, phot_g_n_obs, bp_rp FROM gaiadr4.gaia_source WHERE source_id IN ({})")
def one(ch):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            time.sleep(8 * (k + 1))
    raise RuntimeError
with ThreadPoolExecutor(4) as ex: S = pd.concat(list(ex.map(one, np.array_split(ids, len(ids) // 400 + 1))))
g["source_id"] = g.gaiadr3_source_id.astype(np.int64); g = g.merge(S, on="source_id"); g.to_parquet(sys.argv[1]); print(len(g))
