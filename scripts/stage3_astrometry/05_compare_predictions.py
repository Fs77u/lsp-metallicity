"""Compare measured wobble with companion / dipole predictions (prereg A3).
Statistic per star: dT = T(P_LSP) - mean T(fake periods)  [T = unbiased sum of squared sinusoid coeffs, mas^2],
normalised by pred^2. Stack with weights 1/(s^2+1) (s = noise in ratio units; +1 = intrinsic scatter cap)."""
import os, numpy as np, pandas as pd
W='/home/user/wob'; OUT='/home/user/lsp-massloss/results/stage3_astrometry'; os.makedirs(OUT,exist_ok=True)
R=pd.read_csv(f'{W}/wobble_fits.csv')
AU_KM=1.495979e8; RSUN_AU=0.00465047
R['K_use']=R.K_lsp.fillna(1.5)
R['pred_c']=R.K_use*R.P_test*86400/(2*np.pi)/AU_KM*R.parallax           # mas, companion lower bound
R['dFF']=np.where(R.group=='lsp',R.A_lsp,0.075)/1.086
R['Rstar_AU']=R.radius_flame.fillna(130)*RSUN_AU
R['pred_d']=0.48*R.dFF*R.Rstar_AU*R.parallax                              # mas, dipole typical
R['qual']=(np.abs(R.plx_fit-R.parallax)<5*np.maximum(R.parallax_error,R.plx_fit_err))&(R.sj<0.5)&(R.n_tr>=40)&(R.nullT_n>=4)
R['noise']=np.maximum(R.nullT_sd,np.sqrt(8)*R.lsp_sig1**2)
def stack(d,T,pred,nboot=3000,seed=0):
    x=(T/d[pred]**2).values; s=(d.noise/d[pred]**2).values; w=1/(s**2+1)
    est=np.sum(w*x)/np.sum(w)
    rng=np.random.default_rng(seed); bs=[]
    for _ in range(nboot):
        i=rng.integers(0,len(x),len(x)); bs.append(np.sum(w[i]*x[i])/np.sum(w[i]))
    return est,*np.percentile(bs,[2.5,97.5])
if __name__=='__main__':
    rows=[]
    for grp in ['lsp','control']:
        d=R[R.qual&(R.group==grp)]
        for lab,T in [('P_LSP minus null',d.lsp_T-d.nullT_mean),('fake0.77 minus null',d.fake_T-d.nullT_mean),('P_puls minus null',d.puls_T-d.nullT_mean)]:
            for pred in ['pred_c','pred_d']:
                est,lo,hi=stack(d,T,pred)
                rows.append(dict(group=grp,stat=lab,norm=pred,n=len(d),R=est,lo95=lo,hi95=hi))
        rows.append(dict(group=grp,stat='mean rank of T(P_LSP) among fakes (null 0.5)',n=len(d),R=d.rank_lsp.mean(),lo95=d.rank_lsp.mean()-2*d.rank_lsp.std()/np.sqrt(len(d)),hi95=d.rank_lsp.mean()+2*d.rank_lsp.std()/np.sqrt(len(d))))
    T=pd.DataFrame(rows); T.to_csv(f'{OUT}/stack_ratios.csv',index=False)
    pd.set_option('display.width',200); print(T.round(3).to_string())
    d=R[R.qual&(R.group=='lsp')]
    k=d[d.K_lsp.notna()]; print('measured-K subset n=%d R_c=%.3f (%.3f..%.3f)'%(len(k),*stack(k,k.lsp_T-k.nullT_mean,'pred_c')))
    near=d[d.parallax>1.2]; print('plx>1.2 n=%d R_c=%.3f (%.3f..%.3f)  R_d=%.3f (%.3f..%.3f)'%(len(near),*stack(near,near.lsp_T-near.nullT_mean,'pred_c'),*stack(near,near.lsp_T-near.nullT_mean,'pred_d')[0:3]))
    print('median pred_c %.4f AU, pred_d %.4f AU; median noise-equiv amplitude %.4f AU'%((d.pred_c/d.parallax).median(),(d.pred_d/d.parallax).median(),(np.sqrt(d.noise)/d.parallax).median()))
    R.to_csv(f'{OUT}/wobble_fits_with_pred.csv.gz',index=False)
