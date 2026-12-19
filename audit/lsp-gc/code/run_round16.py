"""Round 16 (PREREG16.md): within-GC LSP offset, XP vs GSP-Spec."""
import json, sys
import numpy as np, pandas as pd
import common as c
rng = np.random.default_rng(1616)
G = c.gc(score_min=1, mrp_max=99); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].copy()
r = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec", "flags_gspspec"]]
G = G.merge(r, on="source_id", how="left").merge(pd.read_parquet(c.D / "xp.parquet").drop_duplicates("source_id")[["source_id", "mh_xgboost"]], on="source_id", how="left"); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
G["lA"] = np.log10(G.Ap.clip(0.003)); G["ap0"] = (G.Ap == 0).astype(float)
fl = G.flags_gspspec.fillna("").astype(str); G["good"] = [(len(x) >= 13 and all(ch in "01" for ch in x[:13])) for x in fl]


def fe(d, covs, y="mh_gspspec"):
    d = d.dropna(subset=[y]).copy(); cnt = d.cluster.value_counts(); d = d[d.cluster.isin(cnt[cnt >= 2].index)]
    def fit(dd):
        cl = sorted(dd.cluster.unique()); F = np.column_stack([(dd.cluster == k).to_numpy(float) for k in cl])
        X = np.column_stack([F, dd.MKs, dd.col0] + [dd[k] for k in covs] + [dd.lsp]); return np.linalg.lstsq(X, dd[y].to_numpy(float), rcond=None)[0][-1]
    b = fit(d); cl = sorted(d.cluster.unique()); idx = {k: np.where(d.cluster.to_numpy() == k)[0] for k in cl}; bs = []
    for _ in range(1000):
        pick = rng.choice(cl, len(cl)); dd = pd.concat([d.iloc[idx[k]] for k in pick])
        dd = dd.assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
        if dd.lsp.nunique() < 2: continue
        bs.append(fit(dd))
    se = float(np.std(bs, ddof=1))
    return {"n": int(len(d)), "n_cl": int(len(cl)), "n_lsp": int(d.lsp.sum()), "b": float(b), "se": se, "ci95": [float(b - 1.96 * se), float(b + 1.96 * se)]}


out = {}
out["V36a XP score>=1"] = fe(G, (), "mh_xgboost")
B = G.dropna(subset=["mh_gspspec", "mh_xgboost"]).copy(); B["d"] = B.mh_gspspec - B.mh_xgboost
out["V36b GSP same stars"] = fe(B, (), "mh_gspspec"); out["V36b XP same stars"] = fe(B, (), "mh_xgboost"); out["V36b GSP-XP"] = fe(B, (), "d")
out["V36c GSP v4-like (score>=3, M_RP<-2)"] = fe(G[(G.score_lpv >= 3) & (G.M_RP < -2)], ())
x, dd = out["V36a XP score>=1"], out["V36b GSP-XP"]
out["verdict"] = ("RVS-SPECIFIC" if (dd["b"] <= -0.05 and dd["b"] / dd["se"] <= -2 and abs(x["b"]) < 2 * x["se"]) else
                  "COMMON" if (x["b"] <= -0.04 and x["b"] / x["se"] <= -2 and abs(dd["b"]) < 2 * dd["se"]) else "undetermined")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for k, v in out.items(): print(k, v if isinstance(v, str) else f"{v['b']:+.3f}±{v['se']:.3f} n={v['n']} cl={v['n_cl']} lsp={v['n_lsp']}")
