"""PREREG31: rvs_spec_sig_to_noise for all sample stars. Usage: python fetch_rvssnr.py IDS.csv OUT.parquet"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
TAP = "https://gea.esac.esa.int/tap-server/tap"
Q = "SELECT u.sid, g.rvs_spec_sig_to_noise, g.grvs_mag FROM tap_upload.ids AS u JOIN gaiadr4.gaia_source AS g ON g.source_id=u.sid"
ids = pd.read_csv(sys.argv[1]).sid.astype(np.int64).unique(); parts = []
for ch in np.array_split(ids, len(ids) // 2000 + 1):
    t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(4):
        try:
            r = requests.post(TAP + "/async", timeout=300, allow_redirects=False, files={"ids": ("ids.xml", b.getvalue())},
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", PHASE="RUN", UPLOAD="ids,param:ids", QUERY=Q))
            job = r.headers.get("Location")
            for _ in range(300):
                ph = requests.get(job + "/phase", timeout=60).text.strip()
                if ph in ("COMPLETED", "ERROR", "ABORTED"):
                    break
                time.sleep(4)
            if ph != "COMPLETED":
                raise RuntimeError(ph)
            parts.append(parse_single_table(io.BytesIO(requests.get(job + "/results/result", timeout=300).content)).to_table().to_pandas()); print("ok", len(parts[-1]), flush=True); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:200], flush=True); time.sleep(5 * (k + 1))
A = pd.concat(parts).rename(columns=str.lower).drop_duplicates("sid").rename(columns={"sid": "source_id"})
A.to_parquet(sys.argv[2]); print("saved", len(A), "finite S/N", int(np.isfinite(A.rvs_spec_sig_to_noise).sum()))
