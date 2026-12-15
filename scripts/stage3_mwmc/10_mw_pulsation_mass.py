"""Stage 3 MW vs MC, step 10 (request from the mixed-model thread): crude pulsation mass for the Galactic
sample and logit LSP ~ [M/H] + log M_puls + luminosity. Gaia DR4 has no periods < ~35 d, so the main OSARG
ridge used in the Clouds (log P 1.2-1.4) is missing and no sequence is visible in log P vs M_RP; the proxy is
the residual of log P (window 1.52-1.80/1.70) from a linear fit in M_RP and BP-RP. Validation printed at the end.
Output: results/stage3_mwmc/mw_pulsation_mass.txt"""
import sys,warnings; warnings.simplefilter('ignore'); sys.path.insert(0,'scripts/stage3_mwmc')
from common import *
from lspml.criteria import is_lsp_period
from lspml.dr4_columns import g_periods_amplitudes
df=pd.read_parquet(ROOT/'data/dr4_lpv_3kpc.parquet'); P,A=g_periods_amplitudes(df); L=is_lsp_period(P,A)
Ap=np.where(~L&np.isfinite(A),A,np.nan); has=np.isfinite(Ap).any(1); i=np.argmax(np.where(np.isfinite(Ap),Ap,-1),1)
aux=pd.DataFrame({'source_id':df.source_id,'p_pul':np.where(has,P[np.arange(len(P)),i],np.nan),'a_pul':np.where(has,Ap[np.arange(len(P)),i],np.nan)})
d=load('xgboost').merge(aux,on='source_id')
for lo,hi in [(-3.8,-3.35),(-3.35,-2.9),(-2.9,-2.45)]:
  s=d[(d.M_RP>=lo)&(d.M_RP<hi)&np.isfinite(d.p_pul)]
  h,e=np.histogram(np.log10(s.p_pul),bins=np.arange(1.5,2.7,0.04)); print(lo,hi,len(s)); print(' '.join(f'{x:.2f}:{n}' for x,n in zip(e[:-1],h)))
from lspml.stats import logistic_irls
print('--- crude MW pulsation mass')
for lo,hi in [(-3.8,-2.9),(-3.8,-2.0)]:
 for win in [(1.52,1.80),(1.52,1.70)]:
  for dust in ['all','|b|>=10']:
    s=d[(d.M_RP>=lo)&(d.M_RP<hi)&np.isfinite(d.p_pul)&np.isfinite(d.bp_rp)].copy()
    if dust!='all': s=s[np.abs(s.b)>=10]
    lp=np.log10(s.p_pul); s=s[(lp>win[0])&(lp<win[1])]; lp=np.log10(s.p_pul)
    X=np.column_stack([np.ones(len(s)),s.M_RP+3,s.bp_rp-3]); b,*_=np.linalg.lstsq(X,lp,rcond=None)
    s['logM']=-2*(lp-X@b)
    X1,_=design(s); b1,s1=logistic_irls(X1,s.lsp_dom.astype(float))
    X2,_=design(s,[s.logM],['lm']); b2,s2=logistic_irls(X2,s.lsp_dom.astype(float))
    X3,_=design(s,[s.logM,np.log10(s.mass_flame.clip(0.3)).fillna(0)],['lm','lf'])
    print(lo,hi,win,dust,len(s),f'mh only {b1[1]:+.2f}±{s1[1]:.2f} | +logM_puls: mh {b2[1]:+.2f}±{s2[1]:.2f} logM {b2[-1]:+.2f}±{s2[-1]:.2f}', 'corr(mh,logM)=%.2f'%np.corrcoef(s.mh,s.logM)[0,1])
print('--- proxy validation')
s=d[(d.M_RP>=-3.8)&(d.M_RP<-2.0)&np.isfinite(d.p_pul)&np.isfinite(d.bp_rp)].copy()
lp=np.log10(s.p_pul); s=s[(lp>1.52)&(lp<1.8)]; lp=np.log10(s.p_pul)
X=np.column_stack([np.ones(len(s)),s.M_RP+3,s.bp_rp-3]); b,*_=np.linalg.lstsq(X,lp,rcond=None); s['logM']=-2*(lp-X@b)
k=s[np.isfinite(s.v_pec)]
print('slope logM vs log v_pec', np.polyfit(np.log10(k.v_pec.clip(5)),k.logM,1)[0], 'thick-thin mean logM', k.logM[k['pop'].isin(['thick','halo'])].mean()-k.logM[k['pop']=='thin'].mean())
q=s[s.a_pul>0]; Xq=np.column_stack([np.ones(len(q)),q.logM,q.M_RP+3,q.bp_rp-3]); be,*_=np.linalg.lstsq(Xq,np.log10(q.a_pul),rcond=None); print('dlogA_pul/dlogM',be[1])
print('plx_over_err median', np.nan)
