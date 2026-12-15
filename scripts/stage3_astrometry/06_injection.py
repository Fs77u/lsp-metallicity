"""Injection-recovery: add a companion-reflex orbit (pred_c, random orientation, circular) or a
dipole-like linear wobble (pred_d, in phase) to the real epoch data and refit."""
import sys, os; sys.path.insert(0,os.path.dirname(__file__))
import numpy as np, pandas as pd
from multiprocessing import Pool
from eplib import explode, design, gls
W='/home/user/wob'; OUT='/home/user/lsp-massloss/results/stage3_astrometry'
R=pd.read_csv(f'{OUT}/wobble_fits_with_pred.csv.gz'); R=R[R.qual&(R.group=='lsp')]
def one(args):
    row,kind,seed=args
    rng=np.random.default_rng(seed)
    e=explode(f'{W}/ep/epoch_ast_{int(row.source_id)}.csv')
    e=e[e.used&np.isfinite(e.w)&np.isfinite(e.t_d)&np.isfinite(e.sw)&(e.sw<50)].copy()
    P=row.P_test; ph=2*np.pi*e.t_d.values/P+rng.uniform(0,2*np.pi)
    s=np.sin(np.radians(e.psi.values)); c=np.cos(np.radians(e.psi.values))
    if kind=='companion':
        a=row.pred_c/np.sqrt(1-rng.uniform(0,1)**2+1e-12)  # a = pred/sin i ; cos i uniform
        a=min(a,10*row.pred_c); cosi=np.sqrt(max(0,1-(row.pred_c/a)**2)); Om=rng.uniform(0,np.pi)
        X=a*np.cos(ph); Y=a*cosi*np.sin(ph)
    else:
        a=row.pred_d; Om=rng.uniform(0,np.pi); X=a*np.cos(ph); Y=0*ph
    dx=X*np.cos(Om)-Y*np.sin(Om); dy=X*np.sin(Om)+Y*np.cos(Om)
    e['w']=e.w.values+dx*s+dy*c
    Ps=[P,row.P_puls,0.77*P]; Xd,names=design(e,Ps,Ps); b,C,info=gls(e,Xd)
    i=names.index(f'x_c_{P:.0f}'); m=b[i:i+4]; Cm=C[i:i+4,i:i+4]
    return dict(source_id=row.source_id,kind=kind,T=m@m-np.trace(Cm),sdT=np.sqrt(2*np.trace(Cm@Cm)),pred_c=row.pred_c,pred_d=row.pred_d)
if __name__=='__main__':
    jobs=[(r,k,i) for i,(_,r) in enumerate(R.iterrows()) for k in ('companion','dipole')]
    with Pool(8) as p: res=pd.DataFrame(p.map(one,jobs,chunksize=4))
    res.to_csv(f'{OUT}/injection.csv',index=False)
    from importlib import import_module
    stack=import_module('05_compare_predictions').stack
    res=res.merge(R[['source_id','nullT_mean','noise']],on='source_id')
    rows=[]
    for k,pred in [('companion','pred_c'),('dipole','pred_d')]:
        d=res[res.kind==k]; est,lo,hi=stack(d,d['T']-d.nullT_mean,pred)
        rows.append(dict(injected=k,norm=pred,n=len(d),R=est,lo95=lo,hi95=hi)); print(rows[-1])
    pd.DataFrame(rows).to_csv(f'{OUT}/injection_summary.csv',index=False)
