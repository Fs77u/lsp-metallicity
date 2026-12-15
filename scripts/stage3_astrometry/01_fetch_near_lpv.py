import sys, os; sys.path.insert(0,'/home/user/lsp-massloss')
from lspml.tap import run
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
Q="""SELECT l.source_id, l.model_phot_frequency, l.model_g_amplitude, l.model_bp_amplitude, l.model_rp_amplitude, l.model_g_phase, l.model_reference_time,
 l.model_rv_frequency, l.model_rv_amplitude, l.model_rv_phase, l.chemical_type, l.score_lpv, l.model_g_mean_mag,
 g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.ruwe, g.astrometric_excess_noise, g.astrometric_n_good_obs_al, g.astrometric_matched_transits,
 g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.phot_g_mean_mag, g.bp_rp, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.radial_velocity
FROM gaiadr4.vari_long_period_variable l JOIN gaiadr4.gaia_source g USING(source_id)
WHERE l.score_lpv>=3 AND g.parallax>0.6 AND g.parallax_over_error>8 AND l.source_id>={lo} AND l.source_id<{hi}"""
SID=6_917_528_997_577_384_320; N=48
os.makedirs('chunks',exist_ok=True)
def fetch(lo,hi,depth=0):
    f=f'chunks/{lo}_{hi}.parquet'
    if os.path.exists(f): return [pd.read_parquet(f)]
    try: d=run(Q.format(lo=lo,hi=hi)).to_pandas()
    except RuntimeError as e:
        if depth>5: raise
        m=(lo+hi)//2; return fetch(lo,m,depth+1)+fetch(m,hi,depth+1)
    d.to_parquet(f); return [d]
E=[SID*i//N for i in range(N)]+[SID+1]
with ThreadPoolExecutor(6) as ex: parts=sum(ex.map(lambda p: fetch(*p), zip(E[:-1],E[1:])),[])
d=pd.concat(parts,ignore_index=True); d.columns=[c.lower() for c in d.columns]
d.to_parquet('lpv_near.parquet'); print(len(d))
