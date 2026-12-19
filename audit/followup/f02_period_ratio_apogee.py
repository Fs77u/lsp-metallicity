"""Follow-up test 2 (pre-registered): LSP defined by period ratio instead of the Eq. 10 amplitude line,
APOGEE sample, fresh Gaia DR4 rows (a02 -> a03).

Definition R (main): stars with >= 2 fundamental periods; LSP if the dominant (largest G amplitude) period is the
longer member of a pair with period ratio 4-15. R-any: LSP if any pair has ratio 4-15; single-period stars excluded.
Model as in the paper: fixed effects for 0.25-mag M_Ks bins from -9, + [Fe/H].
Also: Eq. 10 beta on the fresh build (reproduction) and the number of stars an EDR3-id = DR4-id join would lose.
Usage: python f02_period_ratio_apogee.py FRESH_TABLE OUT.json
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.lspclass import split_fourier  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402


def beta(dd, y):
    lab = np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, ["FE_H"], bins=lab)
    r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef("FE_H")
    return {"n": int(len(dd)), "n_lsp": int(dd[y].sum()), "frac": float(dd[y].mean()), "beta": b, "se": se,
            "z": b / se, "converged": bool(r.converged)}


def verdict(r):
    return "pass" if r["beta"] < 0 and r["z"] <= -3 else ("gray" if r["beta"] < 0 else "fail")


s = pd.read_parquet(sys.argv[1])
out = {}
lpv = s[s.score_lpv >= 3].copy()
rows = []
for f, a in zip(lpv.model_phot_frequency, lpv.model_g_amplitude):
    P, A, _ = split_fourier(f, a)
    ok = np.isfinite(P) & np.isfinite(A) & (P > 0)
    P, A = P[ok], A[ok]
    if len(P) < 2:
        rows.append((len(P), False, False)); continue
    i = int(np.argmax(A)); others = np.delete(P, i)
    r_dom = bool(np.any((P[i] / others >= 4) & (P[i] / others <= 15)))
    rr = P[:, None] / P[None, :]
    r_any = bool(np.any((rr >= 4) & (rr <= 15)))
    rows.append((len(P), r_dom, r_any))
lpv[["nfund", "lsp_R", "lsp_Rany"]] = pd.DataFrame(rows, index=lpv.index)
d = base_cuts(lpv)
out["Eq.10 (paper definition), fresh build"] = beta(d, "lsp_dom")
out["fresh build vs project: n stars"] = {"fresh": int(len(d)), "project": 2723}
# stars an EDR3-id = DR4-id join would drop
out["base sample stars whose DR4 source_id != EDR3 id"] = int((d.source_id != d.edr3_id).sum())
out["all score>=3 LPV matches whose DR4 source_id != EDR3 id"] = int((lpv.source_id != lpv.edr3_id).sum())
d2 = d[d.nfund >= 2]
out["n with >=2 fundamental periods"] = int(len(d2))
out[">=2 periods, Eq.10 (reference)"] = beta(d2, "lsp_dom")
out["R (main)"] = beta(d2, "lsp_R")
out["R-any"] = beta(d2, "lsp_Rany")
out["agreement R vs Eq.10 (>=2 periods)"] = float((d2.lsp_R == d2.lsp_dom.astype(bool)).mean())
out["R (main) + Teff"] = (lambda dd: (lambda X, n: dict(zip(["beta", "se"], fit_logit(X, dd.lsp_R.astype(float).to_numpy(), n).coef("FE_H"))))(
    *design(dd.assign(T=(dd.TEFF - 3800) / 100), ["FE_H", "T"],
            bins=np.unique(np.digitize(dd.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1])[:2]))(d2)
out["verdict (R main)"] = verdict(out["R (main)"])
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
