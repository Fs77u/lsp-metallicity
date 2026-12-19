"""U4 (pre-registered 9a5512e): T11 (boundary) and T14 (occurrence/amplitude/dominance) repeated per survey.
Classification recomputed from the DR4 Fourier fundamentals (split_fourier): dominant = largest G amplitude; y = Eq. 10 on it.
Usage: python u4_boundary_per_survey.py APOGEE_FROM_PROJECT.parquet H03.parquet GALAH_LPV.parquet DR19_NOFLAG.parquet LPV_CACHE_V10.parquet OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "referee5")); sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from t_common import beta, ivw, arrays, apuls, EDGES  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
from auditlib.logit import design  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
ap, gs, glpv, d19, c19, outp = sys.argv[1:7]
A = base_cuts(pd.read_parquet(ap).query("score_lpv>=3")).rename(columns={"FE_H": "FE"})
A["PA"] = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
G = pd.read_parquet(gs); G["PA"] = arrays(G.source_id, pd.read_parquet(glpv))
N = pd.read_parquet(d19); N["PA"] = arrays(N.sid, pd.read_parquet(c19)); N["flagged"] = N.flag_bad.astype(bool) | (N.fe_h_flags.fillna(0) != 0)
def derive(D):
    rows = []
    for P, Am in D.PA:
        P = np.asarray(P, float); Am = np.asarray(Am, float); ok = np.isfinite(P) & np.isfinite(Am) & (P > 0); P, Am = P[ok], Am[ok]
        if len(P) == 0: rows.append((np.nan,) * 6); continue
        i = int(np.argmax(Am)); lsp = (Am < 0.35) & (Am < 1e-7 * P ** 2.5)
        rows.append((P[i], Am[i], float(lsp[i]), float(lsp.any()), float(Am[lsp].max()) if lsp.any() else np.nan,
                     float(Am[~lsp].max()) if (~lsp).any() else 0.0))
    R = pd.DataFrame(rows, columns=["P_d", "A_d", "y_re", "any_re", "A_lsp_re", "Ap_re"], index=D.index)
    D = pd.concat([D, R], axis=1); D["r_re"] = D.A_d / (1e-7 * D.P_d ** 2.5); return D
S = {"APOGEE": derive(A), "GALAH": derive(G)}
Nd = derive(N); S["DR19_noflag"] = Nd; S["DR19_prereg"] = Nd[~Nd.flagged]
def ols_fe(L, col):
    lab = np.unique(np.digitize(L.MKs, EDGES), return_inverse=True)[1]
    X, n, _ = design(L, ["FE"], bins=lab); X = np.asarray(X, float); c, *_ = np.linalg.lstsq(X, L[col].to_numpy(), rcond=None)
    res = L[col].to_numpy() - X @ c; cov = np.linalg.inv(X.T @ X) * res.var(ddof=X.shape[1]); k = n.index("FE")
    return [float(c[k]), float(np.sqrt(cov[k, k])), int(len(L))]
out = {}
for k, D in S.items():
    D = D.dropna(subset=["y_re"]); o = {"n": int(len(D)), "agreement y_re vs y": float((D.y_re == D.y).mean()), "beta (y)": beta(D), "beta (y_re)": beta(D.assign(y=D.y_re))}
    D = D.assign(y=D.y_re)
    for f in (0.5, 0.7): o[f"T11a f={f}"] = beta(D.assign(y=((D.A_d < 0.35) & (D.r_re < f)).astype(float)))
    non = D[D.y == 0]
    for lab, lo, hi in [("r<0.25", 0, 0.25), ("0.25-0.5", 0.25, 0.5), ("0.5-1", 0.5, 1)]:
        g = D[(D.y == 1) & (D.r_re >= lo) & (D.r_re < hi)]; o[f"T11b LSP {lab} vs all non-LSP"] = beta(pd.concat([g, non])); o[f"T11b n {lab}"] = int(len(g))
    Ly = D[D.y == 1].assign(lr=lambda d: np.log10(d.r_re)); o["T11c dlog r/dFe among LSP"] = ols_fe(Ly, "lr")
    o["T14a P(lsp_any)"] = beta(D.assign(y=D.any_re))
    L = D[(D.any_re == 1) & D.A_lsp_re.notna()].assign(la=lambda d: np.log10(d.A_lsp_re)); o["T14b dlogA_LSP/dFe among lsp_any"] = ols_fe(L, "la")
    M = L[L.Ap_re > 0].assign(lap=lambda d: np.log10(d.Ap_re)); o["T14c P(dominant | any, Apuls>0)"] = beta(M); o["T14c +log Apuls"] = beta(M, covs=("FE", "lap"))
    out[k] = o
comb = {}
for dr in ("DR19_noflag", "DR19_prereg"):
    for key in ["T11a f=0.5", "T11a f=0.7", "T11b LSP r<0.25 vs all non-LSP", "T11b LSP 0.25-0.5 vs all non-LSP", "T11b LSP 0.5-1 vs all non-LSP",
                "T14a P(lsp_any)", "T14c P(dominant | any, Apuls>0)", "T14c +log Apuls"]:
        comb[f"{dr}: {key}"] = ivw([out["APOGEE"][key], out["GALAH"][key], out[dr][key]])
out["IVW"] = comb
json.dump(out, open(outp, "w"), indent=1, default=float)
f = lambda r: f"{r['beta']:+.2f}±{r['se']:.2f}" if isinstance(r, dict) else r
for k, o in out.items():
    print("==", k); [print("  ", a, f(b)) for a, b in o.items()]
