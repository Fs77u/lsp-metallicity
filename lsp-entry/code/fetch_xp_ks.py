"""PREREG3 sample X step 2: loose M_G<1 cut, drop MC regions and GALAH-universe stars, take the 450,000 lowest random_index,
add 2MASS Ks and BP-RP, then M_Ks and the final cap (300,000 lowest random_index with M_Ks < -2.5 kept for PREREG4/6;
PREREG3 uses M_Ks < -4.5). Then DR4 LPV rows for the M_Ks < -4.5 stars.
Usage: python fetch_xp_ks.py CHUNKDIR galah_raw.parquet OUT_all.parquet OUT_lpv.parquet"""
import glob, io, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, requests
cd, raw, outp, outl = sys.argv[1:5]
d = pd.concat([pd.read_parquet(f) for f in glob.glob(f"{cd}/*.parquet")]).drop_duplicates("source_id")
print("chunks rows", len(d), flush=True)
d = d[d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100) < 1.0]
ra, dec = np.radians(d.ra), np.radians(d.dec)
def sep(r0, d0):
    r0, d0 = np.radians(r0), np.radians(d0)
    return np.degrees(np.arccos(np.clip(np.sin(dec) * np.sin(d0) + np.cos(dec) * np.cos(d0) * np.cos(ra - r0), -1, 1)))
g = pd.read_parquet(raw)
d = d[~((sep(80.89, -69.76) < 12) | (sep(13.19, -72.83) < 7)) & ~d.source_id.isin(g.gaiadr3_source_id.dropna().astype(np.int64))]
d = d.sort_values("random_index").head(450000); ids = d.source_id.to_numpy(np.int64); print("for Ks", len(d), flush=True)
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
def q(Q, ch):
    for k in range(6):
        try:
            r = requests.post(TAP, timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q.format(",".join(map(str, ch)))))
            r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            time.sleep(8 * (k + 1))
    print("FAIL chunk", flush=True); return pd.DataFrame()
QK = ("SELECT b.source_id, t.ks_m, t.ph_qual, g.bp_rp, g.ruwe, g.rv_renormalised_gof, g.rv_nb_transits, a.mass_flame "
      "FROM gaiadr3.tmass_psc_xsc_best_neighbour AS b "
      "JOIN gaiadr1.tmass_original_valid AS t ON t.designation = b.original_ext_source_id "
      "JOIN gaiadr4.gaia_source AS g ON g.source_id = b.source_id "
      "LEFT OUTER JOIN gaiadr4.ap_xp AS a ON a.source_id = b.source_id WHERE b.source_id IN ({})")  # ruwe/RV/FLAME for PREREG8 R15
CH = np.array_split(ids, len(ids) // 400 + 1); res = []
with ThreadPoolExecutor(8) as ex:
    for j, rr in enumerate(ex.map(lambda c: q(QK, c), CH)):
        res.append(rr)
        if j % 100 == 0: print("Ks", j, len(CH), time.strftime("%H:%M:%S"), flush=True)
K = pd.concat(res)
d = d.merge(K.drop_duplicates("source_id"), on="source_id")
d["MKs"] = d.ks_m + 5 * np.log10(d.parallax / 100); d["FE"] = d.mh_xgboost
d = d[d.MKs < -2.5].sort_values("random_index").head(300000); d.to_parquet(outp); print("X all M_Ks<-2.5:", len(d), flush=True)
ids = d.source_id[d.MKs < -4.5].to_numpy(np.int64); print("LPV lookup", len(ids), flush=True)
QL = ("SELECT source_id, score_lpv, model_phot_frequency, model_g_amplitude, model_rv_amplitude "
      "FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({})")
def ql(ch):
    for k in range(6):
        try:
            from astropy.io.votable import parse_single_table
            r = requests.post(TAP, timeout=300, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=QL.format(",".join(map(str, ch)))))
            r.raise_for_status(); return parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
        except Exception as e:  # noqa: BLE001
            time.sleep(8 * (k + 1))
    print("FAIL lpv chunk", flush=True); return pd.DataFrame()
with ThreadPoolExecutor(8) as ex: L = pd.concat(list(ex.map(ql, np.array_split(ids, len(ids) // 400 + 1))), ignore_index=True)
L = L.rename(columns=str.lower)
for c in L.columns:
    if L[c].dtype == object:
        L[c] = L[c].apply(lambda v: None if v is None else (list(np.asarray(v).ravel().astype(float)) if np.ndim(v) else v))
L.to_parquet(outl); print("LPV rows", len(L), int((L.score_lpv >= 3).sum()))
