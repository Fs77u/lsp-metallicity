"""PREREG3 sample X step 1: Andrae+2023 XP [M/H] cool giants x DR4 gaia_source, in 400 source_id chunks (sync, resumable,
random chunk order). Anonymous async jobs stop at 60 s, so the sky is split. Usage: python fetch_xp.py OUTDIR"""
import io, os, sys, time, requests
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
U = "https://gea.esac.esa.int/tap-server/tap/sync"; MX = 6917528443525529599; N = 400
Q = """SELECT x.source_id, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost, g.ra, g.dec, g.parallax, g.parallax_error,
g.phot_g_mean_mag, g.phot_g_mean_flux_over_error, g.phot_g_n_obs, g.random_index
FROM external.xgboost_table1 AS x JOIN gaiadr4.gaia_source AS g ON g.source_id = x.source_id
WHERE x.source_id BETWEEN {lo} AND {hi} AND x.teff_xgboost BETWEEN 3200 AND 4500 AND x.logg_xgboost < 2
AND g.parallax_over_error > 5 AND g.phot_g_mean_mag BETWEEN 8 AND 14"""
def one(i):
    f = f"{out}/c{i:03d}.parquet"
    if os.path.exists(f): return
    lo, hi = i * (MX // N), (i + 1) * (MX // N) - 1 if i < N - 1 else MX
    for k in range(5):
        try:
            r = requests.post(U, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(lo=lo, hi=hi), MAXREC=500000), timeout=400)
            r.raise_for_status(); pd.read_csv(io.StringIO(r.text)).to_parquet(f); return
        except Exception as e:  # noqa: BLE001
            print("retry", i, str(e)[:60], flush=True); time.sleep(10 * (k + 1))
    print("FAIL", i, flush=True)
order = np.random.default_rng(5).permutation(N)
with ThreadPoolExecutor(6) as ex:
    for j, _ in enumerate(ex.map(one, order)):
        if j % 20 == 0: print(j, time.strftime("%H:%M:%S"), flush=True)
print("done")
