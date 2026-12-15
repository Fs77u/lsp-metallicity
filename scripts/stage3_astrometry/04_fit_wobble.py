"""Fit photocentre wobble at P_test (LSP), P_puls and a fake period 0.77*P_test for every downloaded star."""
import sys, os, glob; sys.path.insert(0,os.path.dirname(__file__))
import numpy as np, pandas as pd
from multiprocessing import Pool
from eplib import explode, design, gls
W='/home/user/wob'
S=pd.read_csv(f'{W}/sample.csv')
def fit_one(row):
    f=f'{W}/ep/epoch_ast_{int(row.source_id)}.csv'
    if not os.path.exists(f): return None
    try:
        e=explode(f)
    except Exception as ex: return None
    e=e[e.used & np.isfinite(e.w) & np.isfinite(e.t_d) & np.isfinite(e.sw) & (e.sw<50)]
    if e.transit_id.nunique()<30: return None
    Ps=[row.P_test,row.P_puls,0.77*row.P_test]
    X,names=design(e,Ps,Ps)
    try: b,C,info=gls(e,X)
    except Exception: return None
    out=dict(source_id=int(row.source_id),group=row.group,**info,plx_fit=b[2],plx_fit_err=np.sqrt(C[2,2]))
    for tag,P in zip(['lsp','puls','fake'],Ps):
        i=names.index(f'x_c_{P:.0f}'); m=b[i:i+4]; Cm=C[i:i+4,i:i+4]
        M=np.array([[m[0],m[1]],[m[2],m[3]]]); sv=np.linalg.svd(M,compute_uv=False)
        T=m@m-np.trace(Cm); varT=2*np.trace(Cm@Cm)+4*m@Cm@m
        j=names.index(f'k_c_{P:.0f}')
        out.update({f'{tag}_a':sv[0],f'{tag}_b':sv[1],f'{tag}_T':T,f'{tag}_sdT':np.sqrt(varT),f'{tag}_sig1':np.sqrt(np.trace(Cm)/4),
                    f'{tag}_xc':m[0],f'{tag}_xs':m[1],f'{tag}_yc':m[2],f'{tag}_ys':m[3],f'{tag}_kc':b[j],f'{tag}_ks':b[j+1]})
    # empirical null: refit with the LSP sinusoid replaced by fake periods (same red-noise level)
    Tf=[]
    for fac in FAKES:
        Pf=fac*row.P_test
        if abs(Pf/365.25-1)<0.1 or abs(Pf/row.P_puls-1)<0.1: continue
        Xf,nf=design(e,[Pf,row.P_puls],[Pf,row.P_puls])
        try: bf,Cf,_=gls(e,Xf,n_iter=2)
        except Exception: continue
        i=nf.index(f'x_c_{Pf:.0f}'); m=bf[i:i+4]; Cm=Cf[i:i+4,i:i+4]; Tf.append(m@m-np.trace(Cm))
    out['nullT_mean']=np.mean(Tf) if Tf else np.nan; out['nullT_sd']=np.std(Tf) if len(Tf)>1 else np.nan
    out['nullT_n']=len(Tf); out['rank_lsp']=np.mean(np.array(Tf)<out['lsp_T']) if Tf else np.nan
    return out
FAKES=[0.62,0.7,0.8,1.25,1.4,1.6]
if __name__=='__main__':
    os.environ['OMP_NUM_THREADS']='1'
    rows=[r for _,r in S.iterrows()]
    with Pool(8) as p: res=[x for x in p.map(fit_one,rows,chunksize=4) if x]
    R=pd.DataFrame(res).merge(S,on=['source_id','group'])
    R.to_csv(f'{W}/wobble_fits.csv',index=False); print(len(R), R.group.value_counts().to_dict())
