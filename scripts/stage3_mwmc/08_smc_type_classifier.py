"""Stage 3 MW vs MC, step 8: classify OGLE-III OSARGs as RGB-/AGB-type with a classifier trained on the
LMC labels (features: M_I, three sorted log periods, their differences; CV accuracy 0.79 vs 0.60 base),
apply it to the SMC, and compare LSP rate and amplitudes within the same predicted type.
Caveat: SMC periods are shifted by metallicity, so the SMC labels are less certain.
Needs ~/ogle catalogues (lspml.ogle3.download) and /mnt/project-files/stage3_mc/detect_*.csv.gz."""
import sys,numpy as np,pandas as pd; sys.path.insert(0,'.')
from lspml import ogle3
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import cross_val_score
DM={'lmc':18.477,'smc':18.977}; AI={'lmc':0.10,'smc':0.05}
def get(g):
  d=ogle3.load('/home/user/ogle',g)
  if g=='lmc': idt=pd.read_fwf(f'/home/user/ogle/{g}/ident.dat',colspecs=[(0,18),(43,46),(47,48)],header=None,names=['id','evo','sp'])
  else: idt=pd.read_fwf(f'/home/user/ogle/{g}/ident.dat',colspecs=[(0,18),(43,44)],header=None,names=['id','sp']); idt['evo']=None
  d=d.merge(idt,on='id'); d['MI']=d.I-DM[g]-AI[g]; return d
L=get('lmc'); S=get('smc')
def feat(d):
  P=np.sort(d[['P1','P2','P3']].to_numpy(float),1)  # short->long
  lp=np.log10(P)
  # periods in pulsation range (<~ D-sequence): keep 3 sorted logs + ratios
  return np.column_stack([d.MI, lp[:,0], lp[:,1], lp[:,2], lp[:,1]-lp[:,0], lp[:,2]-lp[:,1]])
sel=lambda d:(d.type=='OSARG')&(d.sp=='O')&(d.MI>-4.6)&(d.MI<-3.1)
Lt=L[sel(L)]; St=S[sel(S)]
X=feat(Lt); y=(Lt.evo=='AGB').astype(int)
clf=HistGradientBoostingClassifier(max_iter=200)
print('CV acc',cross_val_score(clf,X,y,cv=5).mean(),'base',max(y.mean(),1-y.mean()))
clf.fit(X,y)
St=St.copy(); St['pAGB']=clf.predict_proba(feat(St))[:,1]; Lt=Lt.copy(); Lt['pAGB']=clf.predict_proba(X)[:,1]
for lo,hi in [(-4.6,-4.05),(-4.05,-3.7),(-3.7,-3.4),(-3.4,-3.1)]:
  a=Lt[(Lt.MI>=lo)&(Lt.MI<hi)]; b=St[(St.MI>=lo)&(St.MI<hi)]
  print(lo,hi,'LMC n',len(a),'AGB true %.2f pred %.2f'%((a.evo=='AGB').mean(),(a.pAGB>.5).mean()),'| SMC n',len(b),'pred AGB %.2f'%(b.pAGB>.5).mean())
St[['id','pAGB']].to_csv('/tmp/smc_pagb.csv',index=False); Lt[['id','pAGB','evo']].to_csv('/tmp/lmc_pagb.csv',index=False)

# --- step 2: compare LSP detection rate / amplitudes within predicted type (PR #9 detector output)
rows = []
pred = {"lmc": Lt[["id", "pAGB"]], "smc": St[["id", "pAGB"]]}
for g in ["lmc", "smc"]:
    d = pd.read_csv(f"/mnt/project-files/stage3_mc/detect_{g}.csv.gz").merge(pred[g], on="id")
    d = d[~d.ell_flag]
    d["ptype"] = np.where(d.pAGB > .5, "AGB", "RGB")
    for lo, hi in [(-4.05, -3.7), (-3.7, -3.4), (-3.4, -3.1)]:
        s = d[(d.MI >= lo) & (d.MI < hi)]
        for t, x in s.groupby("ptype"):
            rows.append(dict(galaxy=g, MI_bin=f"{lo}..{hi}", pred_type=t, n=len(x), lsp_rate=x.det.mean(),
                             A_lsp_median=x.A_lsp[x.det].median(), A_main_median=x.A_main.median()))
from pathlib import Path as _P
out = pd.DataFrame(rows)
out.to_csv(_P(__file__).resolve().parents[2] / "results" / "stage3_mwmc" / "smc_type_matched.csv", index=False)
print(out.round(4).to_string(index=False))
