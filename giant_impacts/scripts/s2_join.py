"""S2: join S1 ids to gaia_source (population cuts applied locally), via TAP upload in chunks. Resumable, parallel."""
import io, os, sys, time, glob, requests, numpy as np, pandas as pd
from astropy.table import Table
from astropy.io.votable import parse_single_table
from concurrent.futures import ThreadPoolExecutor
Q = """SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_over_error, g.ruwe, g.ipd_frac_multi_peak,
g.phot_bp_mean_flux_over_error, g.phot_bp_n_obs, g.phot_rp_mean_flux_over_error, g.phot_rp_n_obs, g.phot_variable_score
FROM TAP_UPLOAD.ids AS i JOIN gaiadr4.gaia_source AS g ON g.source_id = i.sid
WHERE g.bp_rp > 1.2 AND g.parallax_over_error > 5 AND g.phot_g_mean_mag < 19"""
os.makedirs("data/s2", exist_ok=True)
def call(chunk):
    b = io.BytesIO(); Table({"sid": np.asarray(chunk, dtype=np.int64)}).write(b, format="votable")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=Q),
                      files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    if "QUERY_STATUS" in r.text[:3000] and "ERROR" in r.text[:3000]: raise RuntimeError(r.text[:300])
    return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
def job(args, depth=0):
    i, chunk = args; f = f"data/s2/{i}.parquet"
    if os.path.exists(f): return
    for _ in range(3):
        try: call(chunk).to_parquet(f); return
        except Exception as e: print("fail", i, len(chunk), str(e)[:100], flush=True); time.sleep(5)
    print("GIVEUP", i, flush=True)
CH = 20000
chunks = []
for f in sorted(glob.glob("data/s1v/*.parquet")):
    ids = pd.read_parquet(f, columns=["SOURCE_ID"]).SOURCE_ID.values
    base = os.path.basename(f).replace(".parquet", "")
    for k in range(int(np.ceil(len(ids)/CH))):
        chunks.append((f"{base}_{k}", ids[k*CH:(k+1)*CH]))
print(len(chunks), "chunks", flush=True)
t = time.time()
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as ex:
    for n, _ in enumerate(ex.map(job, chunks)):
        if n % 20 == 0: print(n, round(time.time()-t), flush=True)
print("done", flush=True)
