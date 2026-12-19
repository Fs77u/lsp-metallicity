"""Round 30 (PREREG30.md): referee robustness of the within-GC LSP offsets (H55-H59)."""
import json, sys, runpy
import numpy as np, pandas as pd
import common as c
from gcfe import gc_fe
OUT = "/mnt/project-files/lsp-gc/results/round30_results.json"
ann = pd.concat([pd.read_parquet(c.D / "dr4_rvs_ann.parquet"), pd.read_parquet(c.D / "dr4_rvs_ann_apogee_mc.parquet")]).drop_duplicates("source_id")
ann["fl"] = ann.flags_gspspec_ann.astype(str)
ann["F1"] = ~ann.fl.str.contains("[23]"); ann["F2"] = ann.fl.str[:7].str.fullmatch("[09]{7}")
mg = pd.read_parquet(c.D / "dr4_rvs.parquet").drop_duplicates("source_id")[["source_id", "mh_gspspec"]]
gl = pd.read_parquet(c.D / "galah_gc_oc.parquet"); gl = gl[gl.flag_fe_h == 0].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
st = pd.read_parquet(c.TH / "stage4_apogee_stars.parquet").sort_values("SNR", ascending=False).drop_duplicates("source_id")
def build(**kw):
    G = c.gc(**kw); G = G[np.isfinite(G.MKs) & np.isfinite(G.col0)].copy(); G["lsp"] = G.lsp_dom.fillna(False).astype(float)
    G = G.merge(ann[["source_id", "mh_gspspec_ann", "teff_gspspec_ann", "F1", "F2"]], on="source_id", how="left").merge(mg, on="source_id", how="left")
    G = G.merge(gl[["gaiadr3_source_id", "fe_h"]].rename(columns={"gaiadr3_source_id": "source_id", "fe_h": "fe_galah"}), on="source_id", how="left")
    G = G.merge(st[["source_id", "FE_H", "FE_H_FLAG"]], on="source_id", how="left"); G["fe_apo"] = np.where(G.FE_H_FLAG == 0, G.FE_H, np.nan)
    return G
SYS = {"ANN": "mh_gspspec_ann", "GALAH": "fe_galah", "APOGEE": "fe_apo"}
def meta(r):
    v = [r[k]["lsp"] for k in SYS]; w = np.array([1 / s ** 2 for _, s in v]); m = float(sum(wi * b for wi, (b, _) in zip(w, v)) / w.sum())
    return {"b": m, "se": float(w.sum() ** -0.5), "z": m / float(w.sum() ** -0.5)}
def block(G, seed):
    r = {k: gc_fe(G, y, seed=seed) for k, y in SYS.items()}; r["MG"] = gc_fe(G, "mh_gspspec", seed=seed); r["meta"] = meta(r); return r
full = build(score_min=1, mrp_max=99); out = {}
out["full (rounds 18-19 sample)"] = block(full, 30)
ex = full[~full.harris_name.isin(["NGC 5139", "NGC 6715"])]
out["H55 no omegaCen/M54"] = block(ex, 30); out["H55 n removed"] = int(len(full) - len(ex))
out["H56 v4-like score>=3, M_RP<-2"] = block(build(score_min=3, mrp_max=-2.0), 30)
out["H57 ANN F1"] = gc_fe(full[full.F1 == True], "mh_gspspec_ann", seed=30); out["H57 ANN F2"] = gc_fe(full[full.F2 == True], "mh_gspspec_ann", seed=30)
# H59 overlap + joint cluster bootstrap
use = {k: set(full.loc[full[y].notna(), "source_id"]) for k, y in SYS.items()}
out["H59 overlap"] = {"ANN&GALAH": len(use["ANN"] & use["GALAH"]), "ANN&APOGEE": len(use["ANN"] & use["APOGEE"]), "GALAH&APOGEE": len(use["GALAH"] & use["APOGEE"]),
                      "all three": len(use["ANN"] & use["GALAH"] & use["APOGEE"]), "sizes": {k: len(v) for k, v in use.items()}}
f0 = out["full (rounds 18-19 sample)"]; w = np.array([1 / f0[k]["lsp"][1] ** 2 for k in SYS]); w = w / w.sum()
def fit1(dd, y):
    dd = dd.dropna(subset=[y, "MKs", "col0", "lsp"]); cnt = dd.cluster.value_counts(); dd = dd[dd.cluster.isin(cnt[cnt >= 2].index)]
    if dd.lsp.nunique() < 2: return np.nan
    cl = sorted(dd.cluster.unique()); F = np.column_stack([(dd.cluster == k).to_numpy(float) for k in cl])
    return np.linalg.lstsq(np.column_stack([F, dd.MKs, dd.col0, dd.lsp]), dd[y].to_numpy(float), rcond=None)[0][-1]
rng = np.random.default_rng(3030); cls = sorted(full.cluster.unique()); idx = {k: np.where(full.cluster.to_numpy() == k)[0] for k in cls}; B = []
for _ in range(1000):
    pick = rng.choice(cls, len(cls)); dd = pd.concat([full.iloc[idx[k]] for k in pick]).assign(cluster=np.repeat(np.arange(len(pick)), [len(idx[k]) for k in pick]).astype(str))
    B.append([fit1(dd, y) for y in SYS.values()])
B = np.array(B); ok = np.all(np.isfinite(B), axis=1); B = B[ok]; mb = B @ w
out["H59 joint bootstrap"] = {"n_ok": int(ok.sum()), "corr": np.corrcoef(B.T).tolist(), "se_each": B.std(axis=0, ddof=1).tolist(),
    "meta_b": float(sum(wi * f0[k]["lsp"][0] for wi, k in zip(w, SYS))), "meta_se_joint": float(mb.std(ddof=1)), "meta_se_independent": f0["meta"]["se"],
    "ratio": float(mb.std(ddof=1) / f0["meta"]["se"])}
json.dump(out, open(OUT, "w"), indent=1, default=float)
# H58 descriptive comparison
sys.argv = ["x", "/tmp/_r14b.json"]; g = runpy.run_path("run_round14.py")
xp = pd.read_parquet(c.D / "xp.parquet").drop_duplicates("source_id")[["source_id", "mh_xgboost"]]
def comp(D, ref, lab):
    D = D.merge(ann[["source_id", "mh_gspspec_ann", "teff_gspspec_ann"]], on="source_id", how="left", suffixes=("_x", "")) if "mh_gspspec_ann" not in D else D
    D = D.dropna(subset=["mh_gspspec_ann", ref]); res = {}
    for nm, s in [("all", D), ("Teff<3500", D[D.teff_gspspec_ann < 3500]), ("Teff>=3500", D[D.teff_gspspec_ann >= 3500])]:
        if len(s) < 10: res[nm] = {"n": int(len(s))}; continue
        dlt = (s.mh_gspspec_ann - s[ref]).to_numpy(float); x = s[ref].to_numpy(float)
        r = {"n": int(len(s)), "pearson_r": float(np.corrcoef(s.mh_gspspec_ann, x)[0, 1]), "median_ANN_minus": float(np.median(dlt)),
             "robust_sd": float(1.4826 * np.median(np.abs(dlt - np.median(dlt)))), "slope_on_ref": float(np.polyfit(x, dlt, 1)[0])}
        if "Ap" in s:
            m = (s.Ap > 0).to_numpy()
            if m.sum() > 10: r["slope_on_logApuls"] = float(np.polyfit(np.log10(s.Ap[m]), dlt[m], 1)[0])
        res[nm] = r
    return res
H58 = {}
for nm, D in [("APOGEE field", g["A"]), ("DR19 field", g["N"]), ("GALAH field", g["G"])]:
    D = D.drop(columns=[k for k in ("mh_gspspec_ann", "teff_gspspec_ann") if k in D]); H58[nm] = comp(D, "FE", nm)
allf = pd.concat([g[k][["source_id"] + (["Ap"] if "Ap" in g[k] else [])] for k in ("A", "N", "G")]).drop_duplicates("source_id").merge(xp, on="source_id")
H58["XP (Andrae) field"] = comp(allf, "mh_xgboost", "XP")
gg = full.drop(columns=["mh_gspspec_ann", "teff_gspspec_ann"]); H58["GC members vs Harris [Fe/H]"] = comp(gg, "feh", "GC")
H58["GC members vs XP"] = comp(gg.merge(xp, on="source_id"), "mh_xgboost", "GCXP")
out["H58"] = H58
json.dump(out, open(OUT, "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
