"""Build a build_fresh-like APOGEE x DR4 table from the project's stage4_apogee_stars.parquet (APOGEE side already joined),
adding the DR4 Fourier models and score_lpv from the Gaia archive. Used because data.sdss.org was unreachable (see REPORT.md).
Dedup as audit/scripts/a03_build.py: drop EXTRATARG bit 4, keep the highest-SNR APOGEE entry per Gaia source.
Usage: python make_apogee_from_project.py STAGE4_APOGEE_STARS.parquet OUT.parquet"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
s = pd.read_parquet(sys.argv[1])
s = s[(s.EXTRATARG.fillna(0).astype(int) & 16) == 0].sort_values("SNR", ascending=False).drop_duplicates("source_id")
ids = s.source_id.astype(np.int64).to_numpy()
Q = "SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})"
def one(ch):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
    raise RuntimeError("failed")
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(4) as ex:
    parts = list(ex.map(one, np.array_split(ids, len(ids) // 400 + 1)))
L = pd.concat(parts).rename(columns=str.lower)
for c in ["model_phot_frequency", "model_g_amplitude"]:
    L[c] = L[c].apply(lambda v: None if v is None else list(np.asarray(v).ravel().astype(float)))
s = s.merge(L, on="source_id", how="left")
s["edr3_id"] = s.GAIAEDR3_SOURCE_ID.astype(np.int64)
print(len(s), "rows;", int((s.score_lpv >= 3).sum()), "score>=3")
s.to_parquet(sys.argv[2])
