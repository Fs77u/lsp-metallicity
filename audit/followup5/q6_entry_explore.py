"""Q6 (EXPLORATORY, written after seeing Q5): where does the signal live with respect to catalogue entry?
Usage: python q6_entry_explore.py <same 5 inputs as q4_q5.py> OUT.json
Splits stars by the amplitude of their largest non-LSP (pulsation) period; 'LSP-only' = no period outside the
Eq. 10 region, i.e. the star is in the catalogue through its LSP alone."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

b17, glpv, gs, d19, c19, outp = sys.argv[1:7]


def beta(dd, covs=("FE",), y="y"):
    if dd[y].nunique() < 2 or len(dd) < 50:
        return None
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, list(covs), bins=lab); r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef("FE")
    return {"n": int(len(dd)), "n_pos": int(dd[y].sum()), "beta": float(b), "se": float(se)}


def ivw(rs):
    rs = [r for r in rs if r]
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    return {"beta": float((w * b).sum() / w.sum()), "se": float(1 / np.sqrt(w.sum()))}


def arrays(sids, L):
    m = {int(s): (f, a) for s, f, a in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude)}
    return [split_fourier(*m[int(s)])[:2] if int(s) in m else (np.array([]), np.array([])) for s in sids]


s = pd.read_parquet(b17); s = s[s.score_lpv >= 3]
A = base_cuts(s).rename(columns={"FE_H": "FE"})
A["PA"] = [split_fourier(f, a)[:2] for f, a in zip(A.model_phot_frequency, A.model_g_amplitude)]
G = pd.read_parquet(gs); G["PA"] = arrays(G.source_id, pd.read_parquet(glpv))
N = pd.read_parquet(d19); N["PA"] = arrays(N.sid, pd.read_parquet(c19))
samples = {"APOGEE_DR17": A, "GALAH_DR4": G, "SDSSV_DR19_new_noflag": N}


def feats(PA):
    P, Am = PA
    ok = np.isfinite(P) & np.isfinite(Am) & (P > 0); P, Am = P[ok], Am[ok]
    if len(P) == 0:
        return np.nan, np.nan, np.nan
    lsp = (Am < 0.35) & (Am < 1e-7 * P ** 2.5)
    ap = Am[~lsp].max() if (~lsp).any() else 0.0
    al = Am[lsp].max() if lsp.any() else 0.0
    return ap, al, float(len(P))


out = {}
bins = [("LSP-only (no pulsation period)", -1, 1e-9), ("A_puls<0.01", 1e-9, 0.01), ("0.01-0.02", 0.01, 0.02),
        ("0.02-0.03", 0.02, 0.03), (">=0.03", 0.03, 9)]
for k, D in samples.items():
    D = D[["MKs", "y", "FE", "PA"]].copy()
    v = [feats(pa) for pa in D.PA]
    D["Ap"] = [a for a, _, _ in v]; D["Al"] = [b for _, b, _ in v]; D = D.dropna(subset=["Ap", "MKs", "FE"])
    r = {"n": int(len(D))}
    for lab, lo, hi in bins:
        m = (D.Ap >= lo) & (D.Ap < hi) if lo >= 0 else (D.Ap == 0)
        sub = D[m]
        r[lab] = {"n": int(m.sum()), "LSP fraction (paper def.)": float(sub.y.mean()) if len(sub) else None,
                  "median [Fe/H]": float(sub.FE.median()) if len(sub) else None}
    # membership of the LSP-only class versus metallicity: logit P(LSP-only) ~ bins + FE
    D["lsp_only"] = (D.Ap == 0).astype(float)
    r["P(LSP-only) ~ FE"] = beta(D, y="lsp_only")
    r["paper beta, all"] = beta(D)
    r["paper beta, excluding LSP-only stars"] = beta(D[D.Ap > 0])
    r["paper beta, A_puls>=0.01"] = beta(D[D.Ap >= 0.01])
    r["paper beta, A_puls>=0.02"] = beta(D[D.Ap >= 0.02])
    out[k] = r
for key in ["P(LSP-only) ~ FE", "paper beta, all", "paper beta, excluding LSP-only stars",
            "paper beta, A_puls>=0.01", "paper beta, A_puls>=0.02"]:
    out.setdefault("combined", {})[key] = ivw([out[k][key] for k in samples])
Path(outp).write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
