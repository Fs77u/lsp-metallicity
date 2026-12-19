"""U1 input: Andrae+2023 XGBoost T_eff/[M/H] (Gaia archive external.xgboost_table1) for all U-test samples (DR3 ids).
Usage: python u0_fetch_xgb.py OUT.parquet ID_PARQUET:COL [ID_PARQUET:COL ...]"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
out = sys.argv[1]; ids = []
for a in sys.argv[2:]:
    f, c = a.rsplit(":", 1); ids.append(pd.read_parquet(f, columns=[c])[c].dropna().astype(np.int64).to_numpy())
ids = np.unique(np.concatenate(ids)); print(len(ids), "ids", flush=True)
parts = []
for ch in np.array_split(ids, len(ids) // 3000 + 1):
    t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids",
                                        QUERY="SELECT u.sid, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost FROM tap_upload.ids AS u "
                                              "JOIN external.xgboost_table1 AS x ON x.source_id=u.sid"),
                              files={"ids": ("ids.xml", b.getvalue())})
            r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:100], flush=True); time.sleep(6 * (k + 1))
    else:
        raise RuntimeError("chunk failed")
X = pd.concat(parts); X.columns = [c.lower() for c in X.columns]; X.to_parquet(out); print(len(X), "rows")
