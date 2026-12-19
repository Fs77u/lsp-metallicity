"""Gaia DR4 for the GALAH giants: DR3->DR4 id, gaia_source columns, NSS memberships, LPV flag.
TAP uploads (2500 ids per sync call, 4 in parallel), resumable cache in lirich/data/cache/.
Output: lirich/data/gaia.parquet, lirich/data/nss.parquet"""
import io, sys, time, glob
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table

D = Path(__file__).resolve().parents[1] / "data"
C = D / "cache"; C.mkdir(parents=True, exist_ok=True)
URL = "https://gea.esac.esa.int/tap-server/tap/sync"

Q_MAP = """SELECT u.sid AS dr3_id, n.source_id, n.angular_distance, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error,
 g.ruwe, g.radial_velocity, g.radial_velocity_error, g.rv_renormalised_gof, g.rv_nb_transits, g.rv_assumed_sb2,
 g.fraction_double_lined, g.vbroad, g.grvs_mag
FROM tap_upload.ids AS u JOIN gaiadr4.dr3_neighbourhood AS n ON n.dr3_source_id=u.sid
JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.probable_match='true'"""

NSS = {"two_body": "SELECT t.source_id, t.solution_type, t.period, t.eccentricity FROM tap_upload.ids AS u JOIN gaiadr4.nss_two_body_orbit AS t ON t.source_id=u.sid",
       "non_linear": "SELECT t.source_id FROM tap_upload.ids AS u JOIN gaiadr4.nss_non_linear_spectro AS t ON t.source_id=u.sid",
       "multiple": "SELECT t.source_id FROM tap_upload.ids AS u JOIN gaiadr4.nss_multiple_orbits AS t ON t.source_id=u.sid",
       "accel": "SELECT t.source_id FROM tap_upload.ids AS u JOIN gaiadr4.nss_acceleration_astro AS t ON t.source_id=u.sid",
       "lpv": "SELECT t.source_id FROM tap_upload.ids AS u JOIN gaiadr4.vari_long_period_variable AS t ON t.source_id=u.sid"}


def call(q, chunk):
    t = Table({"sid": np.asarray(chunk, dtype=np.int64)}); b = io.BytesIO(); t.write(b, format="votable")
    r = requests.post(URL, timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=q),
                      files={"ids": ("ids.xml", b.getvalue())})
    r.raise_for_status()
    if "QUERY_STATUS" in r.text[:3000] and '"ERROR"' in r.text[:3000]:
        raise RuntimeError(r.text[:400])
    return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()


def job(tag, q, i, chunk, depth=0):
    f = C / f"{tag}_{i}.parquet"
    if f.exists():
        return
    for k in range(4):
        try:
            call(q, chunk).to_parquet(f); return
        except Exception as e:
            print("fail", tag, i, len(chunk), str(e)[:120], flush=True); time.sleep(15 * (k + 1))
    if depth < 2:
        h = len(chunk) // 2
        job(tag, q, f"{i}a", chunk[:h], depth + 1); job(tag, q, f"{i}b", chunk[h:], depth + 1)


def run(tag, q, ids, size=2500):
    chunks = np.array_split(ids, len(ids) // size + 1)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda ic: job(tag, q, *ic), enumerate(chunks)))
    fs = glob.glob(str(C / f"{tag}_*.parquet"))
    out = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    out.columns = [c.lower() for c in out.columns]
    print(tag, len(chunks), "chunks,", len(out), "rows", flush=True)
    return out


if __name__ == "__main__":
    g = pd.read_parquet(D / "galah.parquet")
    ids = np.unique(g.gaiadr3_source_id.dropna().astype(np.int64))
    t0 = time.time()
    m = run("map", Q_MAP, ids)
    m = m.sort_values("angular_distance").drop_duplicates("dr3_id")
    for c in m.columns:
        if m[c].dtype == object:
            m[c] = m[c].astype(str)
    m.to_parquet(D / "gaia.parquet")
    dr4 = np.unique(m.source_id.astype(np.int64))
    rows = []
    for tag, q in NSS.items():
        x = run(tag, q, dr4)
        x["table"] = tag
        rows.append(x)
    n = pd.concat(rows, ignore_index=True)
    for c in n.columns:
        if n[c].dtype == object:
            n[c] = n[c].astype(str)
    n.to_parquet(D / "nss.parquet")
    print("done", round(time.time() - t0), "s")
