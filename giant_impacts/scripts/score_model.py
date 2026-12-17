"""Impact-likeness score: classifier trained on simulated S4-passing impacts vs real dwarf variables.
Real stars are used as the 'background' class (true impacts among them are negligible)."""
import pandas as pd, numpy as np, glob, joblib
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import cross_val_predict
s = pd.concat([pd.read_parquet(f) for f in glob.glob('data/simB2650_*.parquet')])
r0 = pd.read_parquet('data/real_slice0.parquet'); r1 = pd.read_parquet('data/real_slice1.parquet')
ren = {'abbe_mag_g_fov':'abbe','std_dev_over_rms_err_mag_g_fov':'sr','skewness_mag_g_fov':'skew','kurtosis_mag_g_fov':'kurt',
       'range_mag_g_fov':'range','trimmed_range_mag_g_fov':'trange'}
r0 = r0.rename(columns=ren); r1 = r1.rename(columns=ren)
def feat(d):
    return pd.DataFrame(dict(la=np.log10(d.abbe.clip(1e-3)), sk=d['skew'], lk=np.log10(d['kurt'] + 3.5), tr=d['trange']/d['range'],
                             ls=np.log10(d.sr), lr=np.log10(d['range'])))
# S1 base cut applied to sims too (same as server query)
base = lambda d: (d.abbe < 1.0) & (d.sr > 1.1) & (d['skew'] < -0.2)
p = s[s.s4 & base(s)]
print("s4 sims", s.s4.sum(), "after base cut", len(p), "retention", round(len(p)/s.s4.sum(), 3))
neg = pd.concat([r0, r1])
X = pd.concat([feat(p), feat(neg)]); y = np.r_[np.ones(len(p)), np.zeros(len(neg))]
w = np.r_[np.full(len(p), len(neg)/len(p)), np.ones(len(neg))]
clf = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31)
pr = cross_val_predict(clf, X, y, cv=5, method='predict_proba', params={'sample_weight': w})[:, 1]
ps, pn = pr[:len(p)], pr[len(p):]
pn0 = pn[:len(r0)]  # slice0 is a complete 1/128 of the sky
nsky = len(r0) * 128
print("real rows slice0", len(r0), "-> sky", nsky)
for budget in (2000, 5000, 10000, 20000):
    thr = np.quantile(pn0, 1 - budget/nsky)
    print(budget, "thr", round(thr, 4), "sim eff (of base-cut s4)", round((ps > thr).mean(), 3),
          "of all s4", round((ps > thr).sum()/s.s4.sum(), 3))
clf.fit(X, y, sample_weight=w); joblib.dump(clf, 'data/score_model.joblib')
