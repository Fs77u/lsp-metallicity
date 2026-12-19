"""Q4 (LSP-boundary sensitivity in three surveys) and Q5 (catalogue-entry collider check), pre-registered in the
addendum of PREREGISTRATION.md (commit 4de67f0).
Usage: python q4_q5.py DR17_FRESH GALAH_LPV GALAH_H03_SAMPLE DR19_NEW_NOFLAG_SAMPLE DR19_NOFLAG_LPV_CACHE OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

b17, glpv, gs, d19, c19, outp = sys.argv[1:7]


def beta(dd, covs=("FE",), y="y"):
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, list(covs), bins=lab); r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef("FE")
    return {"n": int(len(dd)), "n_pos": int(dd[y].sum()), "beta": float(b), "se": float(se)}


def ivw(rs):
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    return {"beta": float((w * b).sum() / w.sum()), "se": float(1 / np.sqrt(w.sum()))}


def arrays(sids, L):
    m = {int(s): (f, a) for s, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude)}
    out = []
    for s in sids:
        if int(s) in m:
            P, A, _ = split_fourier(*m[int(s)]); out.append((P, A))
        else:
            out.append((np.array([]), np.array([])))
    return out


s = pd.read_parquet(b17); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["PA"] = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
G = pd.read_parquet(gs); G["PA"] = arrays(G.source_id, pd.read_parquet(glpv))
N = pd.read_parquet(d19); N["PA"] = arrays(N.sid, pd.read_parquet(c19))
samples = {"APOGEE_DR17": A[["MKs", "y", "FE", "PA"]], "GALAH_DR4": G[["MKs", "y", "FE", "PA"]],
           "SDSSV_DR19_new_noflag": N[["MKs", "y", "FE", "PA"]]}
out = {"check: reproduced y with f=1": {}}


def dom_lsp(PA, f):
    P, Am = PA
    ok = np.isfinite(P) & np.isfinite(Am)
    if not ok.any():
        return np.nan
    i = int(np.argmax(np.where(ok, Am, -np.inf)))
    return float((Am[i] < 0.35) and (Am[i] < f * 1e-7 * P[i] ** 2.5))


# Q4
q4 = {}
for f in [0.3, 0.5, 0.7, 1.0, 1.5, 2.0]:
    rs = {}
    for k, D in samples.items():
        D = D.copy(); D["yf"] = [dom_lsp(pa, f) for pa in D.PA]; D = D.dropna(subset=["yf", "MKs", "FE"])
        if f == 1.0:
            out["check: reproduced y with f=1"][k] = float((D.yf == D.y).mean())
        rs[k] = beta(D, y="yf")
    rs["combined"] = ivw([rs[k] for k in samples])
    q4[f"f={f}"] = rs
c = q4["f=0.5"]["combined"]
q4["verdict"] = "small-sample fragility" if c["beta"] / c["se"] <= -2 else "boundary-driven"
out["Q4"] = q4


# Q5
def puls_lsp(PA, amin):
    P, Am = PA
    ok = np.isfinite(P) & np.isfinite(Am) & (P > 0)
    P, Am = P[ok], Am[ok]
    if len(P) == 0:
        return np.nan, np.nan
    puls = ~((Am < 0.35) & (Am < 1e-7 * P ** 2.5))
    if not puls.any():
        return np.nan, np.nan
    j = int(np.argmax(np.where(puls, Am, -np.inf)))
    if Am[j] < amin:
        return np.nan, np.nan
    r = P / P[j]
    has = bool(((r >= 4) & (r <= 15)).any())
    return float(has), float(np.log10(Am[j]))


q5 = {}
for amin in [0.03, 0.02, 0.05]:
    rs, rsA = {}, {}
    for k, D in samples.items():
        D = D.copy(); v = [puls_lsp(pa, amin) for pa in D.PA]
        D["yq"] = [a for a, _ in v]; D["logAp"] = [b for _, b in v]
        D = D.dropna(subset=["yq", "MKs", "FE"])
        rs[k] = beta(D, y="yq"); rsA[k] = beta(D, covs=("FE", "logAp"), y="yq")
    rs["combined"] = ivw([rs[k] for k in samples]); rsA["combined"] = ivw([rsA[k] for k in samples])
    q5[f"A_puls>={amin}"] = {"main": rs, "with log A_puls": rsA}
c = q5["A_puls>=0.03"]["main"]["combined"]; z = c["beta"] / c["se"]
q5["verdict"] = ("collider through catalogue entry does not create the effect" if z <= -2 else
                 "effect not seen once entry is independent of the LSP" if abs(z) < 1 else "gray")
out["Q5"] = q5
Path(outp).write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
