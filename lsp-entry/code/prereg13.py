"""PREREG13: time-scale LSP label from Gaia epoch G, gate, T1, T2. Usage: python prereg13.py AUDIT_DIR EPOCHDIR prereg1_stars.parquet OUT.json"""
import glob, json, sys
import numpy as np, pandas as pd
from scipy.special import expit
sys.path.insert(0, sys.argv[1])
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
ed, st, outp = sys.argv[2:5]
E = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f"{ed}/b*.parquet"))])
rows = []
for sid, d in E.groupby("source_id"):
    d = d[np.isfinite(d.g_mag) & (d.g_flux_over_error > 20)]
    t, m, e = d.g_obs_time.to_numpy(), d.g_mag.to_numpy(), 1.0857 / d.g_flux_over_error.to_numpy()
    k = np.ones(len(m), bool)
    for _ in range(2):
        if k.sum() < 5: break
        med = np.median(m[k]); s = 1.4826 * np.median(np.abs(m - med)[k])
        if s > 0: k = np.abs(m - med) < 5 * s
    t, m, e = t[k], m[k], e[k]
    if len(t) < 40 or t.max() - t.min() < 1000: continue
    b = np.floor((t - t.min()) / 100).astype(int); means, wv, ns = [], [], []
    for bb in np.unique(b):
        q = b == bb
        if q.sum() >= 3: means.append(m[q].mean()); wv.append(m[q].var(ddof=1)); ns.append(q.sum())
    if len(means) < 5: continue
    means, wv, ns = map(np.array, (means, wv, ns))
    al = np.sqrt(max(means.var(ddof=1) - np.mean(wv / ns), 0)); ash = np.sqrt(max(np.median(wv) - np.median(e) ** 2, 0))
    rows.append((int(sid), al, ash))
V = pd.DataFrame(rows, columns=["source_id", "Along", "Ashort"])
d = V.merge(pd.read_parquet(st), on="source_id").reset_index(drop=True)
d["bin"] = lum_bins(d.MKs.to_numpy(float), 0.25, -9.0, None, 15)
out = {"N usable": int(len(d)), "N catalogued": int(d.E.sum())}
cat = d[d.E == 1]; rng = np.random.default_rng(13); half = rng.random(len(cat)) < 0.5
A, Bh = cat[half], cat[~half]
def lab(x, k, a): return ((x.Along > k * x.Ashort) & (x.Along > a)).astype(float)
def sefp(x, k, a):
    l = lab(x, k, a); return float(l[x.y == 1].mean()), float(l[x.y == 0].mean())
best = max(((k, a) for k in (0.5, 0.75, 1, 1.5, 2, 3) for a in (0.003, 0.005, 0.01, 0.02)), key=lambda ka: np.subtract(*sefp(A, *ka)))
se_t, fp_t = sefp(A, *best); se, fp = sefp(Bh, *best)
out["chosen (k, a_min)"] = list(best); out["train Se, Fp"] = [se_t, fp_t]; out["held-out Se, Fp"] = [se, fp]; out["held-out Se-Fp"] = se - fp
out["held-out n (LSP, non)"] = [int((Bh.y == 1).sum()), int((Bh.y == 0).sum())]
if se - fp < 0.6:
    out["gate"] = "FAILED: no power, T1/T2 not computed"
else:
    out["gate"] = "passed"; d["lab"] = lab(d, *best)
    def beta(dd):
        X, n, _ = design(dd, ["FE"], bins=dd["bin"].to_numpy()); r = fit_logit(X, dd.lab.to_numpy(float), n); b, s = r.coef("FE")
        return {"n": int(len(dd)), "n_pos": int(dd.lab.sum()), "beta": float(b), "se": float(s), "z": float(b / s)}
    out["T1 all giants"] = beta(d); z = out["T1 all giants"]["z"]
    out["T1 verdict"] = ("association seen without the Gaia catalogue (Gaia epoch, time-scale label)" if z < -3.16 else "not seen" if abs(z) < 1 else "gray")
    nc = d[d.E == 0].copy(); out["T2 non-catalogued"] = beta(nc); z2 = out["T2 non-catalogued"]["z"]
    out["T2 verdict"] = "entry-bias reading supported" if z2 > 2 else ("association present outside the catalogue" if z2 < -2 else "unclear")
    out["compare: catalogue-based, same stars"] = beta(d.assign(lab=d.y))
    X, names, _ = design(d, ["FE"], bins=d["bin"].to_numpy()); y = d.lab.to_numpy(float); FE = d.FE.to_numpy(float); binv = d["bin"].to_numpy()
    for bt in (0.0, -0.4):
        res = []
        for _ in range(300):
            p = np.empty(len(d))
            for b in np.unique(binv):
                kk = binv == b; f = np.clip((y[kk].mean() - fp) / (se - fp), 0.01, 0.99); a = np.log(f / (1 - f))
                for _ in range(20):
                    mm = expit(a + bt * FE[kk]).mean(); a += np.log(f / (1 - f)) - np.log(mm / (1 - mm))
                p[kk] = expit(a + bt * FE[kk])
            tt = rng.random(len(d)) < p; yy = np.where(tt, rng.random(len(d)) < se, rng.random(len(d)) < fp).astype(float)
            res.append(float(fit_logit(X, yy, names).coef("FE")[0]))
        out[f"power: observed under beta_true {bt}"] = [float(x) for x in np.percentile(res, [2.5, 50, 97.5])]
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
