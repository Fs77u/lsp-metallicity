"""Side check: catalogue RUWE / astrometric excess noise, LSP vs non-LSP LPVs at fixed G and pulsation period."""
import numpy as np, pandas as pd
d=pd.read_parquet('/home/user/wob/lpv_near_flag.parquet'); d=d[d.P_puls.notna()&d.phot_g_mean_mag.between(5,13)]
d['grp']=np.where(d.has_lsp&d.ratio.between(4,15),'lsp',np.where(~d.has_lsp,'non','other')); d=d[d.grp!='other']
d['aen_AU']=d.astrometric_excess_noise/d.parallax
d['gb']=pd.cut(d.phot_g_mean_mag,[5,8,9,10,11,13]); d['pb']=pd.cut(d.P_puls,[0,60,120,250,2000])
g=d.groupby(['gb','pb','grp'],observed=True).agg(n=('ruwe','size'),ruwe=('ruwe','median'),aen_mas=('astrometric_excess_noise','median'),aen_AU=('aen_AU','median')).unstack('grp')
g.columns=['_'.join(c) for c in g.columns]; g.to_csv('/home/user/lsp-massloss/results/stage3_astrometry/excess_noise_lsp_vs_non.csv'); print(g.round(3))
