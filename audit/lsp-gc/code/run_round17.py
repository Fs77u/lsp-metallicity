"""Round 17 (PREREG17.md): RVS within-GC LSP offset vs data quality and Teff."""
import json, sys
import numpy as np, pandas as pd
import common as c
rng = np.random.default_rng(1717)
G = c.gc(score_min=1, mrp_max=99); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].copy()
r = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")
G = G.merge(r, on="source_id", how="left").merge(pd.read_parquet(c.D / "gc_rvsq.parquet").drop_duplicates("source_id"), on="source_id", how="left") \
     .merge(pd.read_parquet(c.D / "gc_aprvs_calib.parquet").drop_duplicates("source_id"), on="source_id", how="left")
G = G[G.mh_gspspec.notna()].copy(); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
G["lsn"] = np.log10(G.rvs_spec_sig_to_noise.clip(1)); G["lsn_c"] = G.lsn - G.lsn.median(); G["lsp_x_sn"] = G.lsp * G.lsn_c
fl = G.flags_gspspec.fillna("").astype(str); G["bad"] = [0.0 if (len(x) >= 13 and all(ch in "01" for ch in x[:13])) else 1.0 for x in fl]
G["lsp_x_bad"] = G.lsp * G.bad


def fe(d, y, covs, names):
    d = d.dropna(subset=[y, *covs]).copy(); cnt = d.cluster.value_counts(); d = d[d.cluster.isin(cnt[cnt >= 2].index)]
    def fit(dd):
        cl = sorted(dd.cluster.unique()); F = np.column_stack([(dd.cluster == k).to_numpy(float) for k in cl])
        X = np.column_stack([F, dd.MKs, dd.col0] + [dd[k] for k in covs]); return np.linalg.lstsq(X, dd[y].to_numpy(float), rcond=None)[0][-len(covs):]
    b = fit(d); cl = sorted(d.cluster.unique()); idx = {k: np.where(d.cluster.to_numpy() == k)[0] for k in cl}; bs = []
    for _ in range(1000):
        pick = rng.choice(cl, len(cl)); dd = pd.concat([d.iloc[idx[k]] for k in pick])
        dd = dd.assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
        if dd.lsp.nunique() < 2: continue
        bs.append(fit(dd))
    bs = np.array(bs); se = bs.std(axis=0, ddof=1)
    return {"n": int(len(d)), "n_cl": int(len(cl)), "n_lsp": int(d.lsp.sum()), **{nm: [float(b[i]), float(se[i])] for i, nm in enumerate(names) if nm}}


out = {"median S/N_RVS": float(G.rvs_spec_sig_to_noise.median()), "share bad flags": float(G.bad.mean())}
out["V37a"] = fe(G, "mh_gspspec", ("lsn_c", "lsp", "lsp_x_sn"), (None, "LSP", "LSPxlogSN"))
hi = G[G.lsn_c > 0]; lo = G[G.lsn_c <= 0]
out["V37a high S/N split"] = fe(hi, "mh_gspspec", ("lsp",), ("LSP",)); out["V37a low S/N split (descriptive)"] = fe(lo, "mh_gspspec", ("lsp",), ("LSP",))
out["V37b"] = fe(G, "mh_gspspec", ("bad", "lsp", "lsp_x_bad"), (None, "LSP(good)", "LSPxbad"))
out["V37b good flags split"] = fe(G[G.bad == 0], "mh_gspspec", ("lsp",), ("LSP",))
out["V38a teff_gspspec"] = fe(G, "teff_gspspec", ("lsp",), ("LSP",))
s38 = G.dropna(subset=["teff_gspspec"])
out["V38b without teff (same stars)"] = fe(s38, "mh_gspspec", ("lsp",), ("LSP",)); out["V38b with teff"] = fe(s38, "mh_gspspec", ("teff_gspspec", "lsp"), (None, "LSP"))
s39 = G.dropna(subset=["mh_gspspec_calib"])
out["V39 uncalibrated (same stars)"] = fe(s39, "mh_gspspec", ("lsp",), ("LSP",)); out["V39 calibrated"] = fe(s39, "mh_gspspec_calib", ("lsp",), ("LSP",))
ia, ib, hs = out["V37a"]["LSPxlogSN"], out["V37b"]["LSPxbad"], out["V37a high S/N split"]["LSP"]
gq = out["V37b good flags split"]["LSP"]
sup = ((ia[0] / ia[1] >= 2) or (ib[0] / ib[1] <= -2)) and (abs(hs[0]) < 0.05 or abs(gq[0]) < 0.05)
out["H37 verdict"] = "SUPPORTED" if sup else ("REFUTED" if hs[0] <= -0.10 else "grey")
t, w0, w1 = out["V38a teff_gspspec"]["LSP"], out["V38b without teff (same stars)"]["LSP"], out["V38b with teff"]["LSP"]
out["H38 verdict"] = "SUPPORTED" if (t[0] / t[1] <= -2 and abs(w1[0]) <= 0.5 * abs(w0[0])) else ("REFUTED" if t[0] >= 0 else "grey")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
for k, v in out.items(): print(k, v)
