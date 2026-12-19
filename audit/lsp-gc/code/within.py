import numpy as np, pandas as pd
from stats import labels
rng = np.random.default_rng(7)


def b_req(dd, fecol):
    dd = dd.dropna(subset=[fecol, "MKs", "col0", "lA"])
    lab = labels(dd, "MKs", "f_ks"); X = np.column_stack([pd.get_dummies(lab).to_numpy(float), dd.col0.to_numpy(float)])
    r = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]  # noqa: E731
    fe, la = r(dd[fecol].to_numpy(float)), r(dd.lA.to_numpy(float))
    bs = []
    for _ in range(1000):
        i = rng.integers(0, len(fe), len(fe)); bs.append(np.mean(fe[i] * la[i]) / np.var(la[i]))
    return {"n": int(len(dd)), "b_req": float(np.mean(fe * la) / np.var(la)), "se": float(np.std(bs, ddof=1))}


def within_gc(dd, fecol):
    dd = dd.dropna(subset=[fecol]).copy()
    cnt = dd.cluster.value_counts(); dd = dd[dd.cluster.isin(cnt[cnt >= 2].index)]
    cl = sorted(dd.cluster.unique())
    def fit(d):
        Fx = np.column_stack([(d.cluster == k).to_numpy(float) for k in cl])
        X = np.column_stack([Fx, d.MKs, d.col0, d.lA]); return np.linalg.lstsq(X, d[fecol].to_numpy(float), rcond=None)[0][-1]
    b = fit(dd); idx = {k: np.where(dd.cluster.to_numpy() == k)[0] for k in cl}; bs = []
    for _ in range(1000):
        pick = rng.choice(cl, len(cl)); d = pd.concat([dd.iloc[idx[k]] for k in pick])
        # relabel duplicates so fixed effects stay per draw
        d = d.assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
        clb = sorted(d.cluster.unique()); Fx = np.column_stack([(d.cluster == k).to_numpy(float) for k in clb])
        X = np.column_stack([Fx, d.MKs, d.col0, d.lA]); bs.append(np.linalg.lstsq(X, d[fecol].to_numpy(float), rcond=None)[0][-1])
    return {"n": int(len(dd)), "n_cl": int(len(cl)), "b_gc": float(b), "se": float(np.std(bs, ddof=1))}


