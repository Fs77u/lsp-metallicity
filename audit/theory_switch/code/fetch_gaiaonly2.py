"""Second step for PREREG22: 2MASS K and AllWISE W4 for the cached Gaia-only LPV rows, async upload jobs in chunks.
Usage: python fetch_gaiaonly2.py LPVONLY.parquet OUT.parquet"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
TAP = "https://gea.esac.esa.int/tap-server/tap"
QS = {"tm": ("SELECT u.sid, t.ks_m FROM tap_upload.ids AS u JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tn ON tn.source_id=u.sid "
             "JOIN gaiadr1.tmass_original_valid AS t ON t.designation=tn.original_ext_source_id"),
      "wi": ("SELECT u.sid, w.w4mpro, w.ph_qual AS w_ph_qual, w.cc_flags FROM tap_upload.ids AS u JOIN gaiadr3.allwise_best_neighbour AS wn ON wn.source_id=u.sid "
             "JOIN gaiadr1.allwise_original_valid AS w ON w.allwise_oid=wn.allwise_oid")}
def run(q, ch):
    t = Table({"sid": ch}); b = io.BytesIO(); t.write(b, format="votable")
    r = requests.post(TAP + "/async", timeout=300, allow_redirects=False, files={"ids": ("ids.xml", b.getvalue())},
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", PHASE="RUN", UPLOAD="ids,param:ids", QUERY=q))
    job = r.headers.get("Location"); ph = ""
    for _ in range(300):
        ph = requests.get(job + "/phase", timeout=60).text.strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"):
            break
        time.sleep(4)
    if ph != "COMPLETED":
        raise RuntimeError(ph + " " + requests.get(job + "/error", timeout=60).text[:300])
    return parse_single_table(io.BytesIO(requests.get(job + "/results/result", timeout=300).content)).to_table().to_pandas()
V = pd.read_parquet(sys.argv[1]); ids = V.source_id.astype(np.int64).to_numpy(); out = V.copy()
for name, q in QS.items():
    parts = []
    for ch in np.array_split(ids, len(ids) // 1000 + 1):
        for k in range(4):
            try:
                parts.append(run(q, ch)); print(name, "chunk ok", len(parts[-1]), flush=True); break
            except Exception as e:  # noqa: BLE001
                print(name, "retry", str(e)[:300], flush=True); time.sleep(5 * (k + 1))
    K = pd.concat(parts).rename(columns=str.lower).drop_duplicates("sid")
    for c in K.columns:
        if K[c].dtype == object:
            K[c] = K[c].apply(lambda v: v.decode() if isinstance(v, bytes) else ("" if v is None else str(v)))
    out = out.merge(K.rename(columns={"sid": "source_id"}), on="source_id", how="left")
out.to_parquet(sys.argv[2]); print("saved", len(out), "with K", int(out.ks_m.notna().sum()), "with W4", int(out.w4mpro.notna().sum()))
