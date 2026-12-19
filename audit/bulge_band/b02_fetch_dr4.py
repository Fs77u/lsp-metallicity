"""DR4 LPV Fourier models (G/BP/RP) + crowding columns + XGBoost Teff for matched stars. Writes data/bb_dr4.parquet"""
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from lspml.tap import run
Q = """SELECT lpv.source_id, lpv.score_lpv, lpv.model_phot_num_frequencies, lpv.model_phot_frequency,
 lpv.model_g_amplitude, lpv.model_bp_amplitude, lpv.model_rp_amplitude, lpv.model_g_amplitude_error,
 lpv.model_bp_amplitude_error, lpv.model_rp_amplitude_error, lpv.model_g_qr5_residuals, lpv.model_phot_multiband_info,
 gs.blended, gs.astrometric_excess_noise, gs.ipd_frac_multi_peak, gs.ruwe, gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag,
 x.teff_xgboost, x.mh_xgboost
FROM gaiadr4.vari_long_period_variable AS lpv JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
LEFT OUTER JOIN external.xgboost_table1 AS x ON x.source_id = lpv.source_id WHERE lpv.source_id IN ({ids})"""
m = pd.read_parquet(ROOT / 'data/bb_match.parquet'); ids = m.g_source_id.astype('int64').tolist()
chunks = [ids[i:i + 300] for i in range(0, len(ids), 300)]
def job(c):
    for k in range(4):
        try: return run(Q.format(ids=','.join(map(str, c))), sync=True).to_pandas()
        except Exception as e: print('retry', repr(e)[:120], flush=True)
    return pd.DataFrame()
with ThreadPoolExecutor(4) as ex: out = pd.concat(list(ex.map(job, chunks)), ignore_index=True)
for c in out.columns:
    if out[c].dtype == object and c.startswith('model_'): out[c] = out[c].apply(lambda v: [float(z) for z in v] if hasattr(v, '__len__') and not isinstance(v, str) else None)
out.to_parquet(ROOT / 'data/bb_dr4.parquet'); print(len(out), 'rows of', len(ids))
