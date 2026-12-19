"""Fetch DR4 LPV Fourier amplitudes (G, BP, RP, RV), DR3 photometry and 2MASS Ks for GC + field source_ids.
Usage: python fetch.py GC_MEMBERS.csv H03.parquet DR19.parquet OUTDIR"""
import io, sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.table import Table
from astropy.io.votable import parse_single_table
gm, h03, dr19, out = sys.argv[1:5]; out = Path(out); out.mkdir(parents=True, exist_ok=True)
ids = pd.concat([pd.read_csv(gm).source_id, pd.read_parquet(h03).source_id, pd.read_parquet(dr19).sid]).dropna().astype(np.int64).unique()
print("ids", len(ids))
URL = "https://gea.esac.esa.int/tap-server/tap/sync"
def q(query, name):
    t = Table({"sid": ids}); b = io.BytesIO(); t.write(b, format="votable")
    for k in range(5):
        try:
            r = requests.post(URL, timeout=600, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", UPLOAD="ids,param:ids", QUERY=query),
                              files={"ids": ("ids.xml", b.getvalue())})
            r.raise_for_status(); T = parse_single_table(io.BytesIO(r.content)).to_table()
            D = T.to_pandas()
            for c in D.columns:
                if D[c].dtype == object:
                    D[c] = D[c].apply(lambda v: None if v is None else list(np.asarray(v, dtype=float).ravel()) if np.ndim(v) else v)
            D.to_parquet(out / name); print(name, len(D)); return D
        except Exception as e:  # noqa: BLE001
            print("retry", name, str(e)[:200], flush=True); time.sleep(5 * (k + 1))
q("SELECT l.source_id, l.score_lpv, l.model_phot_frequency, l.model_g_amplitude, l.model_bp_amplitude, l.model_rp_amplitude, "
  "l.model_rv_amplitude, l.model_rv_frequency, l.model_phot_num_frequencies, l.model_phot_multiband_info "
  "FROM tap_upload.ids AS u JOIN gaiadr4.vari_long_period_variable AS l ON l.source_id=u.sid", "lpv_bands.parquet")
q("SELECT g.source_id, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.phot_g_n_obs, g.parallax, g.parallax_error, "
  "t.ks_m, t.ks_msigcom, t.ph_qual FROM tap_upload.ids AS u JOIN gaiadr3.gaia_source AS g ON g.source_id=u.sid "
  "LEFT OUTER JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS n ON n.source_id=g.source_id "
  "LEFT OUTER JOIN gaiadr3.tmass_psc_xsc_join AS j ON j.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid "
  "LEFT OUTER JOIN gaiadr1.tmass_original_valid AS t ON t.designation=j.original_psc_source_id", "dr3_phot_2mass.parquet")
