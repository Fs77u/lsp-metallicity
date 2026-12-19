"""Round 15 (PREREG15.md): within-GC LSP vs non-LSP with GSP-Spec."""
import json, sys
import numpy as np, pandas as pd
import common as c
rng = np.random.default_rng(1515)
G = c.gc(score_min=1, mrp_max=99); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].copy()
r = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec", "flags_gspspec"]]
G = G.merge(r, on="source_id", how="left"); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
G["lA"] = np.log10(G.Ap.clip(0.003)); G["ap0"] = (G.Ap == 0).astype(float)
fl = G.flags_gspspec.fillna("").astype(str); G["good"] = [(len(x) >= 13 and all(ch in "01" for ch in x[:13])) for x in fl]


def fe(d, covs):
    d = d.dropna(subset=["mh_gspspec"]).copy(); cnt = d.cluster.value_counts(); d = d[d.cluster.isin(cnt[cnt >= 2].index)]
    def fit(dd):
        cl = sorted(dd.cluster.unique()); F = np.column_stack([(dd.cluster == k).to_numpy(float) for k in cl])
        X = np.column_stack([F, dd.MKs, dd.col0] + [dd[k] for k in covs] + [dd.lsp]); return np.linalg.lstsq(X, dd.mh_gspspec.to_numpy(float), rcond=None)[0][-1]
    b = fit(d); cl = sorted(d.cluster.unique()); idx = {k: np.where(d.cluster.to_numpy() == k)[0] for k in cl}; bs = []
    for _ in range(1000):
        pick = rng.choice(cl, len(cl)); dd = pd.concat([d.iloc[idx[k]] for k in pick])
        dd = dd.assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
        if dd.lsp.nunique() < 2: continue
        bs.append(fit(dd))
    se = float(np.std(bs, ddof=1))
    return {"n": int(len(d)), "n_cl": int(len(cl)), "n_lsp": int(d.lsp.sum()), "b": float(b), "se": se, "ci95": [float(b - 1.96 * se), float(b + 1.96 * se)]}


out = {"primary": fe(G, ())}
p = out["primary"]
out["verdict"] = ("COMMON BIAS POSSIBLE" if (p["b"] <= -0.04 and p["b"] / p["se"] <= -2) else
                  "NO COMMON BIAS DETECTED" + (" and EXCLUDES the field effect" if p["ci95"][0] > -0.075 else "") if abs(p["b"]) < 2 * p["se"] else "grey")
out["secondary + logA, A=0 indicator"] = fe(G[np.isfinite(G.Ap)], ("lA", "ap0"))
out["secondary good flags"] = fe(G[G.good], ())
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
