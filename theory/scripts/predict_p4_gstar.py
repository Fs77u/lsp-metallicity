import sys; sys.path[:0]=['theory','.','theory/scripts']
import numpy as np, pandas as pd
from lsptheory.mode import population
from lspml.stats import logistic_irls
import run_mode as rm
def fitpars(where,g,s):
    best=None
    for g0 in np.geomspace(0.3,10,25):
        for adet in np.geomspace(0.05,5,30):
            f,b,_=rm.stats(g,s,g0,adet,n=8000,where=where)
            cost=((f-0.35)/0.05)**2+((b+0.88)/0.1)**2
            if best is None or cost<best[0]: best=(cost,g0,adet)
    return best[1:]
rows=[]
for where,gts in (("saturation",(0.6,0.8,1.0)),("growth",(0.5,1.0))):
  for gt in gts:
    for sg in (0.3,0.6,1.0):
      g0,adet=fitpars(where,gt,sg)
      rng=np.random.default_rng(11); n=80000
      mh=rng.normal(-0.3,0.35,n); _,A=population(mh,gt,sg,g0,rng=rng,where=where)
      det=A>adet; ampsl=np.polyfit(mh[det],np.log10(A[det]),1)[0]
      for err in (0.0,0.15):
        mo=mh+err*rng.standard_normal(n)
        bs=[]
        grid=np.arange(0,2.01,0.05)
        for gc in grid:
          c=np.median((A*10**(gc/2*mh))[det])
          y=det&(A*10**(gc/2*mo)>c)
          b,_=logistic_irls(np.column_stack([np.ones(n),mo]),y.astype(float)); bs.append(b[1])
        bs=np.array(bs); i=np.where(np.diff(np.sign(bs))!=0)[0]
        gstar=np.interp(0,[bs[i[0]],bs[i[0]+1]],[grid[i[0]],grid[i[0]+1]]) if len(i) else np.nan
        b08=bs[np.isclose(grid,0.8)][0]; b10=bs[np.isclose(grid,1.0)][0]
        rows.append(dict(model=where,gamma_true=gt,sig_g=sg,mh_err=err,amp_slope_detected=ampsl,gamma_star=gstar,beta_cut08=b08,beta_cut10=b10,dbeta_dgamma=np.gradient(bs,grid)[np.argmin(abs(grid-gstar)) if np.isfinite(gstar) else 0]))
out=pd.DataFrame(rows); print(out.round(3).to_string(index=False)); out.to_csv('theory/results/p4_prediction.csv',index=False)
