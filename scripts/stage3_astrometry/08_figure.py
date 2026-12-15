import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib_fontja
O='/home/user/lsp-massloss/results/stage3_astrometry'
R=pd.read_csv(f'{O}/wobble_fits_with_pred.csv.gz'); d=R[R.qual&(R.group=='lsp')]
S=pd.read_csv(f'{O}/stack_ratios.csv'); I=pd.read_csv(f'{O}/injection_summary.csv')
fig,ax=plt.subplots(1,2,figsize=(12,5))
a=ax[0]; amp=np.sqrt(np.clip(d.lsp_T-d.nullT_mean,0,None))/d.parallax; up=np.sqrt(np.clip(d.lsp_T-d.nullT_mean,0,None)+2*d.noise)/d.parallax
pc=d.pred_c/d.parallax; pdp=d.pred_d/d.parallax
o=np.argsort(pc.values)
a.scatter(pc,up,s=6,c='#888',label='各星の揺れの上限（95%相当）')
a.plot([0.01,1],[0.01,1],'C3-',label='伴星説の下限（これより上にあるはず）')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(0.02,0.6); a.set_ylim(0.005,2)
a.set_xlabel('伴星説が要求する最小の揺れ K·P/2π [AU]'); a.set_ylabel('測った重心の揺れ（上限）[AU]')
from matplotlib.ticker import NullFormatter; a.xaxis.set_minor_formatter(NullFormatter()); a.set_xticks([0.03,0.1,0.3]); a.set_xticklabels(['0.03','0.1','0.3']); a.set_title('LSP星 1,059星：伴星なら赤線より上'); a.legend(fontsize=8,loc='upper left')
frac=np.mean(up<pc); a.text(0.03,1.2*0.005*1,'赤線より下: %.0f%%'%(100*frac),fontsize=10)
b=ax[1]
vals=[('観測 LSP周期',S.query("group=='lsp' and stat=='P_LSP minus null' and norm=='pred_c'").iloc[0]),
      ('伴星を混ぜた場合',I.query("injected=='companion'").iloc[0])]
vals2=[('観測 LSP周期',S.query("group=='lsp' and stat=='P_LSP minus null' and norm=='pred_d'").iloc[0]),
       ('対照星(偽周期)',S.query("group=='control' and stat=='P_LSP minus null' and norm=='pred_d'").iloc[0]),
       ('双極子を混ぜた場合',I.query("injected=='dipole'").iloc[0])]
ys=0; labels=[]
for lab,r in vals:
    b.errorbar(r.R,ys,xerr=[[r.R-r.lo95],[r.hi95-r.R]],fmt='o',color='C3'); labels.append('伴星説比: '+lab); ys+=1
for lab,r in vals2:
    b.errorbar(r.R,ys,xerr=[[r.R-r.lo95],[r.hi95-r.R]],fmt='s',color='C0'); labels.append('双極子比: '+lab); ys+=1
b.axvline(1,color='k',ls=':'); b.set_yticks(range(ys)); b.set_yticklabels(labels,fontsize=9); b.set_xscale('symlog',linthresh=0.5); b.set_xlim(-0.2,10)
b.set_xlabel('揺れの強さ（予言=1、2乗の比、95%区間）'); b.set_title('予言との比較（偽周期で雑音を差し引き）')
plt.tight_layout(); plt.savefig(f'{O}/fig_astrometric_wobble.png',dpi=130); print(frac)
