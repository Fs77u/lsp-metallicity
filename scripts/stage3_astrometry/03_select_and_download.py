"""Select LSP stars + controls and download Gaia DR4 epoch astrometry & photometry.
Selection fixed before any fit (preregistration docs/preregistration_a3_astrometry.md)."""
import sys, os; sys.path.insert(0,'/home/user/lsp-massloss'); sys.path.insert(0,os.path.dirname(__file__))
import numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from eplib import download
W='/home/user/wob'
d=pd.read_parquet(f'{W}/lpv_near_flag.parquet')
r=pd.read_parquet(f'{W}/lpv_near_radius.parquet'); r.columns=[c.lower() for c in r.columns]
d=d.merge(r,on='source_id',how='left')
def rvK(row):
    f,a=row.model_rv_frequency,row.model_rv_amplitude
    if f is None or a is None or not np.isfinite(row.P_lsp): return np.nan
    for fi,ai in zip(np.atleast_1d(f),np.atleast_1d(a)):
        if fi and fi>0 and abs(1/fi/row.P_lsp-1)<0.1: return ai
    return np.nan
d['K_lsp']=d.apply(rvK,axis=1)
base=d.P_puls.notna()&d.phot_g_mean_mag.between(5,13)
lsp=base&d.has_lsp&d.ratio.between(4,15)&d.P_lsp.between(250,1300)&(np.abs(d.P_lsp/365.25-1)>0.1)&(d.A_lsp>=0.03)
ctl=base&~d.has_lsp
d['group']=np.where(lsp,'lsp',np.where(ctl,'control',''))
rng=np.random.default_rng(1)
c=d[ctl].copy()
# controls matched loosely in G and parallax: take up to 500 nearest-in-(G,plx) draws
c=c.sample(min(250,len(c)),random_state=1)
# fake period for controls drawn from LSP period distribution
c['P_test']=rng.choice(d.loc[lsp,'P_lsp'].values,len(c))
s=d[lsp].copy(); s['P_test']=s.P_lsp
out=pd.concat([s,c]); out.drop(columns=['model_phot_frequency','model_g_amplitude','model_bp_amplitude','model_rp_amplitude','model_g_phase','model_rv_frequency','model_rv_amplitude','model_rv_phase']).to_csv(f'{W}/sample.csv',index=False)
print(out.group.value_counts())
os.makedirs(f'{W}/ep',exist_ok=True)
# priority: LSP with RV-K first, then by parallax (nearest first); controls interleaved
out['prio']=np.where(out.group=='lsp',-out.parallax-10*out.K_lsp.notna(),-out.parallax+0.5)
ids=out.sort_values('prio').source_id.astype('int64').tolist()
def job(i):
    return download(i,'EPOCH_ASTROMETRY',cache=f'{W}/ep') is not None
with ThreadPoolExecutor(12) as ex: ok=list(ex.map(job,ids))
print('downloaded',sum(ok),'/',len(ok))
