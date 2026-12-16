"""Stage 4 C2 (disk vs halo), step 1: Gaia DR4 proper motions and radial velocities for the
stage-3 LPV sample (parallax/error>5, XGBoost [M/H], outside the Magellanic Clouds) and the
APOGEE-matched LPVs, via anonymous TAP uploads of source_ids (3000 per sync call, 4 in parallel).
Output: /home/user/work/kin/*.parquet -> data/stage4_kin.parquet"""
import io, time, glob
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
ROOT = Path(__file__).resolve().parents[2]
W = Path("/home/user/work/kin"); W.mkdir(parents=True, exist_ok=True)
s = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet")
q = (s.parallax_over_error > 5) & s.mh_xgboost.notna() & (~s.mc.astype(bool))
a = pd.read_parquet("/mnt/project-files/stage4_apogee/stage4_apogee_stars.parquet")
ids = np.unique(np.concatenate([s.source_id[q].to_numpy(), a.source_id[~a.mc.astype(bool)].to_numpy()])).astype(np.int64)
Q = """SELECT gs.source_id, gs.pmra, gs.pmdec, gs.pmra_error, gs.pmdec_error, gs.pmra_pmdec_corr,
 gs.parallax, gs.parallax_error, gs.radial_velocity, gs.radial_velocity_error
FROM tap_upload.ids AS u JOIN gaiadr4.gaia_source AS gs ON gs.source_id=u.sid"""


def call(chunk):
    t = Table({"sid": chunk}); b = io.BytesIO(); t.write(b, format="votable")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=Q),
                      files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    if "QUERY_STATUS" in r.text[:3000] and "ERROR" in r.text[:3000]:
        raise RuntimeError(r.text[:300])
    return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()


def job(i, chunk, depth=0):
    f = W / f"{i}.parquet"
    if f.exists():
        return
    for k in range(3):
        try:
            call(chunk).to_parquet(f); return
        except Exception as e:
            print("fail", i, len(chunk), str(e)[:100], flush=True); time.sleep(5)
    if depth < 3:
        h = len(chunk) // 2
        job(f"{i}a", chunk[:h], depth + 1); job(f"{i}b", chunk[h:], depth + 1)


if __name__ == "__main__":
    chunks = np.array_split(ids, len(ids) // 3000 + 1)
    print(len(ids), "ids in", len(chunks), "chunks", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda ic: job(*ic), enumerate(chunks)))
    k = pd.concat([pd.read_parquet(f) for f in glob.glob(str(W / "*.parquet"))])
    k.columns = [c.lower() for c in k.columns]
    k = k.drop_duplicates("source_id")
    (ROOT / "data").mkdir(exist_ok=True)
    k.to_parquet(ROOT / "data" / "stage4_kin.parquet")
    print(len(k), "rows,", k.radial_velocity.notna().sum(), "with RV;", round(time.time() - t0), "s")
