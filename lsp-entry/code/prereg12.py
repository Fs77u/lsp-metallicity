"""PREREG12 M1-M3. Usage: python prereg12.py AUDIT_DIR lc_asassn.parquet prereg1_stars.parquet OUT.json"""
import json, sys
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
sys.path.insert(0, sys.argv[1])
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
R = pd.read_parquet(sys.argv[2]); S = pd.read_parquet(sys.argv[3]); outp = sys.argv[4]
d = R.merge(S, on="source_id"); d = d[d.usable].copy().reset_index(drop=True)
d["obs"] = d["lsp_f1.0"].astype(float); d["bin"] = lum_bins(d.MKs.to_numpy(float), 0.25, -9.0, None, 15)
rng = np.random.default_rng(20261219)
cat = d[d.E == 1].copy()
def sefp(c):
    return float(c.obs[c.y == 1].mean()), float(c.obs[c.y == 0].mean())
def boot_sefp(c, n):
    out = []
    for _ in range(n):
        b = c.iloc[rng.integers(0, len(c), len(c))]; out.append(sefp(b))
    return np.array(out)
out = {"N usable": int(len(d)), "N catalogued calibration stars": int(len(cat))}
Se, Fp = sefp(cat); B = boot_sefp(cat, 2000)
out["M1 Se, Fp"] = {"Se": Se, "Fp": Fp, "Se sd": float(B[:, 0].std()), "Fp sd": float(B[:, 1].std())}
lo = cat[cat.lsig <= cat.lsig.quantile(1 / 3)]; Se3, Fp3 = sefp(lo); B3 = boot_sefp(lo, 2000)
out["M1 variant least-variable tercile"] = {"n": int(len(lo)), "Se": Se3, "Fp": Fp3, "Se sd": float(B3[:, 0].std()), "Fp sd": float(B3[:, 1].std())}
def logit_fe(dd, y):
    X, n, _ = design(dd, ["FE"], bins=lum_bins(dd.MKs.to_numpy(float), 0.5, -9.0, None, 20)); r = fit_logit(X, dd[y].to_numpy(float), n, ridge=1e-6)
    b, se = r.coef("FE"); return {"n": int(len(dd)), "beta": float(b), "se": float(se), "z": float(b / se)}
cat["correct"] = (cat.obs == cat.y).astype(float)
out["M1 differential: P(correct) vs FE, DR4 LSP stars"] = logit_fe(cat[cat.y == 1], "correct")
out["M1 differential: P(correct) vs FE, DR4 non-LSP stars"] = logit_fe(cat[cat.y == 0], "correct")
X, names, _ = design(d, ["FE"], bins=d["bin"].to_numpy()); y = d.obs.to_numpy(float)
def c1(yy):
    r = fit_logit(X, yy, names); return float(r.coef("FE")[0])
obs_beta = c1(y); out["observed C1 beta"] = obs_beta
binv = d["bin"].to_numpy(); ub = np.unique(binv); FE = d.FE.to_numpy(float)
def sim(beta_true, se, fp):
    p = np.empty(len(d))
    for b in ub:
        k = binv == b; f = np.clip((y[k].mean() - fp) / (se - fp), 0.01, 0.99)
        # a_b so that the mean true fraction in the bin equals f
        a = np.log(f / (1 - f)) - beta_true * FE[k].mean()
        for _ in range(20):
            m = expit(a + beta_true * FE[k]).mean(); a += (np.log(f / (1 - f)) - np.log(m / (1 - m)))
        p[k] = expit(a + beta_true * FE[k])
    t = rng.random(len(d)) < p
    return (np.where(t, rng.random(len(d)) < se, rng.random(len(d)) < fp)).astype(float)
for bt in (0.0, -0.2, -0.4, -0.6):
    res = []
    for k in range(1000):
        se, fp = B[rng.integers(0, len(B))]
        try: res.append(c1(sim(bt, se, fp)))
        except Exception: pass
    res = np.array(res); q = np.percentile(res, [2.5, 50, 97.5])
    out[f"M2 beta_true {bt}"] = {"n_sim": int(len(res)), "median observed": float(q[1]), "2.5%": float(q[0]), "97.5%": float(q[2]),
                                  "attenuation (median/true)": (float(q[1] / bt) if bt else None),
                                  "fraction of sims at or above observed": float((res >= obs_beta).mean())}
m = out["M2 beta_true -0.4"]
out["M2 verdict"] = ("ASAS-SN C1 is consistent with a true slope of -0.4 diluted by misclassification" if m["2.5%"] <= obs_beta <= m["97.5%"]
                     else "misclassification alone cannot explain the weak ASAS-SN slope" if obs_beta > m["97.5%"] else "observed below the -0.4 range")
# M3
Xb = pd.get_dummies(pd.Series(binv).astype(int)).astype(float).to_numpy()
def mle(dd_idx, se, fp):
    Xm, f, yy = Xb[dd_idx], FE[dd_idx], y[dd_idx]
    keep = Xm.sum(0) > 0; Xm = Xm[:, keep]
    def nll(th):
        p = fp + (se - fp) * expit(Xm @ th[:-1] + th[-1] * f); p = np.clip(p, 1e-9, 1 - 1e-9)
        return -(yy * np.log(p) + (1 - yy) * np.log(1 - p)).sum()
    th0 = np.zeros(Xm.shape[1] + 1); r = minimize(nll, th0, method="L-BFGS-B"); return float(r.x[-1])
def m3(Bsrc, se0, fp0, nb=500):
    pt = mle(np.arange(len(d)), se0, fp0); bs = []
    for _ in range(nb):
        se, fp = Bsrc[rng.integers(0, len(Bsrc))]; bs.append(mle(rng.integers(0, len(d), len(d)), se, fp))
    sd = float(np.std(bs, ddof=1)); return {"beta": pt, "se_boot": sd, "z": pt / sd, "2.5%": float(np.percentile(bs, 2.5)), "97.5%": float(np.percentile(bs, 97.5))}
out["M3 corrected beta"] = m3(B, Se, Fp)
z = out["M3 corrected beta"]["z"]
out["M3 verdict"] = ("association seen in external photometry after correcting for misclassification" if z < -3.13 else "not seen" if abs(z) < 1 else "gray")
out["M3 variant least-variable tercile Se,Fp"] = m3(B3, Se3, Fp3, nb=200)
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
