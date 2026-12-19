"""GALAH DR4 giants (Data Central TAP), split in logg slices. Output lirich/data/galah.parquet"""
import io, time
from pathlib import Path
import numpy as np, pandas as pd, requests

OUT = Path(__file__).resolve().parents[1] / "data"; OUT.mkdir(exist_ok=True)
URL = "https://datacentral.org.au/vo/tap/sync"
COLS = ("sobject_id, gaiadr3_source_id, teff, e_teff, logg, e_logg, fe_h, e_fe_h, flag_sp, flag_fe_h, vsini, mass, age, "
        "a_li, a_li_upp_lim, e_a_li_low, e_a_li_upp, flag_a_li, ew_li, rv_comp_1, rv_comp_2, rv_gaia_dr3, snr_px_ccd3")
edges = np.round(np.arange(1.0, 3.55, 0.05), 2)
parts = []
for lo, hi in zip(edges[:-1], edges[1:]):
    q = (f"SELECT {COLS} FROM galah_dr4.mainstartable WHERE flag_sp=0 AND logg>={lo} AND logg<{hi} "
         f"AND teff>=3800 AND teff<=5600 AND fe_h>=-1.0 AND fe_h<=0.5")
    for k in range(4):
        try:
            r = requests.post(URL, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=q), timeout=300)
            r.raise_for_status()
            d = pd.read_csv(io.StringIO(r.text)); break
        except Exception as e:
            print("retry", lo, str(e)[:100]); time.sleep(10)
    parts.append(d); print(lo, len(d), flush=True)
g = pd.concat(parts, ignore_index=True)
g.to_parquet(OUT / "galah.parquet")
print(len(g), "rows")
