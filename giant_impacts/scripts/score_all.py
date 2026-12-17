"""Merge S1 (vari stats) and S2 (star info), apply population cuts, compute impact-likeness score, rank."""
import pandas as pd, numpy as np, glob, joblib, sys
v = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("data/s1v/*.parquet"))]).rename(columns={"SOURCE_ID": "source_id"})
g = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("data/s2/*.parquet"))])
g.columns = [c.lower() for c in g.columns]
d = v.merge(g, on="source_id")
d = d[(d.parallax > 100*10**((2.5*d.bp_rp + 1.5 - d.phot_g_mean_mag)/5))]
ren = {'abbe_mag_g_fov':'abbe','std_dev_over_rms_err_mag_g_fov':'sr','skewness_mag_g_fov':'skew','kurtosis_mag_g_fov':'kurt',
       'range_mag_g_fov':'range','trimmed_range_mag_g_fov':'trange','pearson_mag_g_rp':'pear_grp','spearman_g_bp':'spear_gbp',
       'abbe_mag_bp':'abbe_bp','abbe_mag_rp':'abbe_rp'}
d = d.rename(columns=ren)
def feat(d):
    return pd.DataFrame(dict(la=np.log10(d['abbe'].clip(1e-3)), sk=d['skew'], lk=np.log10(d['kurt'] + 3.5), tr=d['trange']/d['range'],
                             ls=np.log10(d['sr']), lr=np.log10(d['range']), pg=d['pear_grp'], sb=d['spear_gbp'],
                             lab=np.log10(d['abbe_bp'].clip(1e-3)), lar=np.log10(d['abbe_rp'].clip(1e-3))))
clf = joblib.load("data/score_model2.joblib")
d["score"] = clf.predict_proba(feat(d))[:, 1]
d = d.sort_values("score", ascending=False).reset_index(drop=True)
print(len(v), "S1 rows;", len(g), "joined;", len(d), "in population")
print(d.score.describe(percentiles=[.5, .9, .99, .997]).round(4).to_string())
for n in (1000, 5000, 10000): print(n, "score threshold", round(d.score.iloc[min(n, len(d))-1], 4))
d.to_parquet(sys.argv[1] if len(sys.argv) > 1 else "data/scored.parquet")
