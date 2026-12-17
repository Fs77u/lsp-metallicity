import pandas as pd, numpy as np, glob
d = pd.concat([pd.read_parquet(f) for f in glob.glob("data/incl_*.parquet")])
d["inv"] = d.std_dev_over_rms_err_mag_g_fov.notna()
d["sig1"] = d.phot_g_mean_flux_error*np.sqrt(d.phot_g_n_obs)/d.phot_g_mean_flux
d["gb"] = np.floor(d.phot_g_mean_mag*2)/2
print(len(d), d.inv.mean())
print(d.groupby("gb").agg(n=("inv","size"), fin=("inv","mean"), s10=("sig1",lambda x: x.quantile(.1)), s50=("sig1","median"), nobs=("phot_g_n_obs","median")).to_string())
floor = d.groupby("gb").sig1.quantile(.25)
d["Q"] = d.sig1/d.gb.map(floor)
d["qb"] = pd.cut(d.Q,[0,0.8,1,1.2,1.5,2,3,5,10,1e9])
print(d.groupby("qb").agg(n=("inv","size"), fin=("inv","mean"), sr=("std_dev_over_rms_err_mag_g_fov","median")).to_string())
print(d.phot_variable_flag.value_counts())
print(pd.crosstab(d.inv, d.phot_variable_flag))
