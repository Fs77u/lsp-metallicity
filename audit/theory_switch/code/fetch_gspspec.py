"""Gaia DR4 RVS GSP-Spec calibrated [M/H] + flags for the DR4 ids of the three samples. Usage: python fetch_gspspec.py INPUT_DIR OUT.parquet"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
inp = Path(sys.argv[1])
ids = np.unique(np.concatenate([pd.read_parquet(inp / "h03_sample.parquet").source_id.dropna().astype(np.int64),
                                pd.read_parquet(inp / "dr19_new_noflag_with_aspcap.parquet").sid.astype(np.int64),
                                pd.read_parquet(inp / "apogee_build.parquet").source_id.astype(np.int64)]))
parts = []
Q = "SELECT u.sid, a.mh_gspspec_calib, a.flags_gspspec FROM tap_upload.ids AS u JOIN gaiadr4.ap_rvs AS a ON a.source_id=u.sid"
for ch in np.array_split(ids, len(ids) // 3000 + 1):
    t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(5):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=Q), files={"ids": ("ids.xml", b.getvalue())})
            r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:200], flush=True); time.sleep(5 * (k + 1))
S = pd.concat(parts).rename(columns=str.lower)
S["flags_gspspec"] = S.flags_gspspec.apply(lambda v: v.decode() if isinstance(v, bytes) else ("" if v is None else str(v)))
f = S.flags_gspspec.fillna("")
S["mh_rvs_strict"] = S.mh_gspspec_calib.where((f.str.len() >= 13) & (f.str[:13] == "0" * 13))
S.to_parquet(sys.argv[2]); print(len(ids), "ids", len(S), "rows", int(S.mh_gspspec_calib.notna().sum()), "with [M/H]", int(S.mh_rvs_strict.notna().sum()), "strict")
