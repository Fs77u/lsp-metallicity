"""T13-T16 (pre-registered, PREREGISTRATION.md addendum 4, commit 95dbd36).
Usage: python t13_16.py APOGEE_FROM_PROJECT.parquet H03_SAMPLE.parquet GALAH_RAW.parquet GALAH_LPV.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta, apuls, EDGES  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.logit import fit_logit, design, robust_cov  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
ap, h03, graw, glpv, outp = sys.argv[1:6]
out = {}
s = pd.read_parquet(ap); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
def fitX(d, covs=("FE",), y="y", xcol="MKs", edges=EDGES):
    lab = np.unique(np.digitize(d[xcol], edges), return_inverse=True)[1]
    X, n, _ = design(d, list(covs), bins=lab); yy = d[y].astype(float).to_numpy(); r = fit_logit(X, yy, n)
    return r, np.asarray(X, float), yy, n
# T13
def t13(d):
    r, X, yy, n = fitX(d); k = n.index("FE")
    hp = (d.source_id.astype(np.int64) // (2**35 * 4**7)).to_numpy()
    C = robust_cov(X, yy, r.beta, groups=hp); b, se = r.coef("FE")
    return {"n": int(len(d)), "pixels": int(len(np.unique(hp))), "beta": float(b), "model SE": float(se), "CR1 SE": float(np.sqrt(C[k, k])), "ratio": float(np.sqrt(C[k, k]) / se)}
out["T13 APOGEE"] = t13(A)
G = pd.read_parquet(h03).rename(columns={})
G = G.assign(y=G.lsp_dom.astype(float))
if "source_id" in G: out["T13 GALAH"] = t13(G.dropna(subset=["MKs", "FE"]))
# T14
t14 = {"(a) P(lsp_any)": beta(A.assign(y=A.lsp_any.astype(float)))}
L = A[A.lsp_any.astype(bool) & A.amp_lsp.notna()].assign(la=lambda d: np.log10(d.amp_lsp))
lab = np.unique(np.digitize(L.MKs, EDGES), return_inverse=True)[1]
X, n, _ = design(L, ["FE"], bins=lab); X = np.asarray(X, float)
c, *_ = np.linalg.lstsq(X, L.la.to_numpy(), rcond=None); res = L.la.to_numpy() - X @ c
cov = np.linalg.inv(X.T @ X) * res.var(ddof=X.shape[1]); k = n.index("FE")
t14["(b) dlog10 A_LSP/d[Fe/H] among lsp_any"] = [float(c[k]), float(np.sqrt(cov[k, k])), int(len(L))]
L["Ap"] = [apuls(split_fourier(f, a)[:2])[0] for f, a in zip(L.model_phot_frequency, L.model_g_amplitude)]
M = L[L.Ap > 0].assign(lap=lambda d: np.log10(d.Ap))
t14["(c) P(dominant | lsp_any, A_puls>0)"] = beta(M)
t14["(c) + log10 A_puls"] = beta(M, covs=("FE", "lap"))
out["T14"] = t14
# T15
r0, X0, _, _ = None, None, None, None
dk = A.MKs - (-6.92 - 0.62 * A.FE); A2 = A.assign(DK=dk)
ed = np.arange(dk.min() - 0.01, dk.max() + 0.25, 0.25)
lab = np.unique(np.digitize(A2.DK, ed), return_inverse=True)[1]
Xb, nb, _ = design(A2, [], bins=lab); Xb = np.asarray(Xb, float); rb = fit_logit(Xb, A2.y.to_numpy(float), nb)
p0 = 1 / (1 + np.exp(-Xb @ rb.beta)); rng = np.random.default_rng(15); t15 = {}
for sg in (0.05, 0.10, 0.20):
    bs = []
    for _ in range(200):
        ys = (rng.random(len(A2)) < p0).astype(float); fn = A2.FE + rng.normal(0, sg, len(A2))
        dkn = A2.MKs - (-6.92 - 0.62 * fn)
        r, *_ = fitX(A2.assign(y=ys, FE=fn, DKN=dkn), xcol="DKN", edges=np.arange(dkn.min() - 0.01, dkn.max() + 0.25, 0.25))
        bs.append(r.coef("FE")[0])
    t15[f"sigma={sg}"] = {"mean spurious beta": float(np.mean(bs)), "sd": float(np.std(bs))}
out["T15"] = t15
# T16
g = pd.read_parquet(graw); Lp = pd.read_parquet(glpv)
q = (g.flag_sp == 0) & (g.flag_fe_h == 0) & (g.snr_px_ccd3 >= 30) & (g.logg < 2) & g.teff.between(3200, 4500) & (g.gaiadr3_source_id > 0)
g = g[q & ~((g.c_fe - g.o_fe) > 0.2).fillna(False)].sort_values("snr_px_ccd3", ascending=False).drop_duplicates("gaiadr3_source_id")
with np.errstate(invalid="ignore", divide="ignore"):
    g["MKs"] = g.ks_m - np.clip(g.a_ks.fillna(0), 0, None) + 5 * np.log10(g.parallax / 100)
g = g[(g.parallax / g.parallax_error > 5) & (g.MKs < -4.5)].copy(); g["FE"] = g.fe_h
lpv3 = set(Lp.source_id[Lp.score_lpv >= 3].astype(np.int64))
g["entry"] = g.gaiadr3_source_id.astype(np.int64).isin(lpv3)
lab_ = dict(zip(G.gaiadr3_source_id.astype(np.int64), G.lsp_dom.astype(float)))
g["lab"] = g.gaiadr3_source_id.astype(np.int64).map(lab_)
ent = g.entry & g.lab.notna(); med = g.FE.median()
t16 = {"n giants": int(len(g)), "n entrants with label": int(ent.sum()), "entrants beta": beta(g[ent].assign(y=g.lab[ent]))}
for nm, fill in [("(i) non-entrants 0", lambda d: 0.0), ("(ii) non-entrants 1", lambda d: 1.0),
                 ("(iii) 1 above median FE", lambda d: (d.FE > med).astype(float)), ("(iv) 1 below median FE", lambda d: (d.FE <= med).astype(float))]:
    h = g[ent | ~g.entry].copy(); f = fill(h); h["y"] = np.where(ent.loc[h.index], h.lab, f)
    t16[nm] = beta(h)
out["T16"] = t16
json.dump(out, open(outp, "w"), indent=1); print(json.dumps(out, indent=1))
