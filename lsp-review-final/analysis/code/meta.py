import numpy as np, json
from math import erf, sqrt
def tq(df):  # t 0.975 quantiles small df
    return {1:12.706,2:4.303,3:3.182,4:2.776}[df]
def re(b,s,label):
    b=np.array(b);s=np.array(s);w=1/s**2;k=len(b)
    m=(w*b).sum()/w.sum();se=1/np.sqrt(w.sum());Q=(w*(b-m)**2).sum()
    tau2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum()))
    ws=1/(s**2+tau2);mr=(ws*b).sum()/ws.sum();ser=1/np.sqrt(ws.sum())
    # HKSJ
    q=(ws*(b-mr)**2).sum()/(k-1);sehk=ser*np.sqrt(max(q,1))
    ci_hk=[mr-tq(k-1)*sehk,mr+tq(k-1)*sehk]
    pi=[mr-tq(k-2)*np.sqrt(tau2+ser**2),mr+tq(k-2)*np.sqrt(tau2+ser**2)] if k>2 else None
    I2=max(0,(Q-(k-1))/Q) if Q>0 else 0
    p=None
    return dict(label=label,fixed=[round(m,3),round(se,3)],Q=round(Q,2),df=k-1,I2=round(I2,2),tau=round(np.sqrt(tau2),3),
      DL=[round(mr,3),round(ser,3)],HKSJ_95CI=[round(x,3) for x in ci_hk],pred_95=[round(x,3) for x in pi] if pi else None)
out=[re([-0.36,-0.27,-0.82],[0.11,0.10,0.13],"pre-registered DR19 (as in paper, duplicates not removed)"),
     re([-0.36,-0.27,-0.55],[0.11,0.10,0.11],"flag-free DR19 (post hoc)"),
     re([-0.32,-0.27,-0.53],[0.12,0.10,0.11],"flag-free DR19, duplicates removed per Sect 4.3"),
     re([-0.47,-0.32,-0.73],[0.13,0.11,0.13],"Teff>3500, flag-free DR19"),
     re([-0.47,-0.32,-1.08],[0.13,0.11,0.17],"Teff>3500, pre-registered DR19")]
for o in out: print(json.dumps(o))
json.dump(out,open('/mnt/project-files/lsp-review-final/analysis/meta_analysis.json','w'),indent=1)
