"""Gaia DR3 pmra, pmdec, parallax, radial_velocity for the DR3 ids of the three samples. Usage: python fetch_kin.py INPUT_DIR OUT.parquet"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
inp = Path(sys.argv[1])
ids = np.unique(np.concatenate([pd.read_parquet(inp / "h03_sample.parquet").gaiadr3_source_id.astype(np.int64),
                                pd.read_parquet(inp / "dr19_new_noflag_with_aspcap.parquet").sid.astype(np.int64),
                                pd.read_parquet(inp / "apogee_build.parquet").GAIAEDR3_SOURCE_ID.astype(np.int64)]))
ids = ids[ids > 0]; parts = []
for ch in np.array_split(ids, len(ids) // 3000 + 1):
    t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(5):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids",
                                        QUERY="SELECT u.sid, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.radial_velocity FROM tap_upload.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id=u.sid"),
                              files={"ids": ("ids.xml", b.getvalue())})
            r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:100], flush=True); time.sleep(5 * (k + 1))
K = pd.concat(parts).rename(columns=str.lower); K.to_parquet(sys.argv[2]); print(len(ids), "ids", len(K), "rows", int(K.radial_velocity.notna().sum()), "with RV")
