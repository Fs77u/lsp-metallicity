"""Within-GC fixed-effects estimator used in rounds 15-19 (documented in REPORT_ja.md, section 'RVSの星団内比較の方法')."""
import numpy as np, pandas as pd


def gc_fe(d, y, covs=(), names=None, nboot=1000, seed=0, min_per_cluster=2, coef="lsp"):
    """y ~ cluster fixed effects + M_Ks + (BP-RP)_0 + covs + coef; returns the last coefficient (or the named ones) with a
    cluster bootstrap (clusters resampled with replacement; each draw of a cluster gets its own fixed effect)."""
    rng = np.random.default_rng(seed)
    cols = [*covs, coef]
    d = d.dropna(subset=[y, "MKs", "col0", *cols]).copy()
    cnt = d.cluster.value_counts(); d = d[d.cluster.isin(cnt[cnt >= min_per_cluster].index)]
    def fit(dd):
        cl = sorted(dd.cluster.unique()); F = np.column_stack([(dd.cluster == k).to_numpy(float) for k in cl])
        X = np.column_stack([F, dd.MKs, dd.col0] + [dd[k] for k in cols]); return np.linalg.lstsq(X, dd[y].to_numpy(float), rcond=None)[0][-len(cols):]
    b = fit(d); cl = sorted(d.cluster.unique()); idx = {k: np.where(d.cluster.to_numpy() == k)[0] for k in cl}; bs = []
    for _ in range(nboot):
        pick = rng.choice(cl, len(cl)); dd = pd.concat([d.iloc[idx[k]] for k in pick])
        dd = dd.assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
        if dd[coef].nunique() < 2: continue
        bs.append(fit(dd))
    bs = np.array(bs); se = bs.std(axis=0, ddof=1)
    names = names or cols
    r = {"n": int(len(d)), "n_cl": int(len(cl)), "n_lsp": int(d[coef].sum()) if coef == "lsp" else None, "n_boot_ok": int(len(bs))}
    for i, nm in enumerate(names):
        if nm: r[nm] = [float(b[i]), float(se[i])]
    return r
