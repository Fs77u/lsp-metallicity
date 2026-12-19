"""Rebuild the APOGEE DR17 main sample from the 天文 library table stage4_apogee/stage4_apogee_stars.parquet
(APOGEE DR17 x Gaia DR4 LPV score>=3, 9,240 rows; REPRODUCIBILITY.md step 2') plus Gaia DR4 Fourier arrays
re-fetched by source_id. Output has the columns switch_test.load_apogee() expects (score_lpv, model_* arrays).
Usage: python build_apogee.py STAGE4.parquet OUT.parquet"""
import io, sys, time
import numpy as np, pandas as pd, requests
from astropy.io.votable import parse_single_table
s = pd.read_parquet(sys.argv[1]); ids = np.unique(s.source_id.astype(np.int64))
Q = ("SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_rv_amplitude "
     "FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})")
parts = []
for ch in np.array_split(ids, len(ids) // 300 + 1):
    for k in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); parts.append(parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()); break
        except Exception as e:  # noqa: BLE001
            print("retry", str(e)[:80], flush=True); time.sleep(8 * (k + 1))
L = pd.concat(parts, ignore_index=True).rename(columns=str.lower)
for c in ("model_phot_frequency", "model_g_amplitude", "model_rv_amplitude"):
    L[c] = L[c].apply(lambda v: None if v is None else list(np.ma.filled(np.ma.asarray(v, float), np.nan).ravel()))
out = s.merge(L, on="source_id", how="left")
out.to_parquet(sys.argv[2]); print(len(s), "rows;", int(out.score_lpv.notna().sum()), "with DR4 LPV row;", int((out.score_lpv >= 3).sum()), "score>=3")
