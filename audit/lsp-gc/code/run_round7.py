"""Round 7 (PREREG7.md): cluster LSP-dominance logit in M_Ks vs M_RP bins. Usage: python run_round7.py OUT.json"""
import json, sys
import numpy as np, pandas as pd
import common as c
from auditlib.logit import fit_logit, design, bootstrap
G = c.gc(); G = G[(G.Ap > 0) & np.isfinite(G.MKs) & np.isfinite(G.col0)].copy()
G["lsp"] = G.lsp_dom.fillna(False).astype(float); G["lap"] = np.log10(G.Ap)


def est(dd, lum, covs, lo, hi):
    def fit(d):
        lab = c.lum_bins(d[lum].to_numpy(), 0.5, lo, hi, min_count=15)
        X, n, _ = design(d, ["feh", *covs], bins=lab); return fit_logit(X, d.lsp.to_numpy(float), n, maxiter=300)
    r = fit(dd); b, se = r.coef("feh")
    def f(idx):
        rr = fit(dd.iloc[idx]); return rr.coef("feh")[0] if rr.converged else np.nan
    v, fails = bootstrap(f, dd.cluster.to_numpy(), n_boot=1000, seed=11); v = v[np.isfinite(v)]
    return {"n": int(len(dd)), "n_lsp": int(dd.lsp.sum()), "beta": float(b), "se_hess": float(se), "se_clboot": float(np.std(v, ddof=1)),
            "boot_fail": int(fails), "converged": bool(r.converged)}


out = {}
kl, kh = float(np.floor(G.MKs.min())), float(np.ceil(G.MKs.max()))
for name, covs in [("V22a none", ()), ("V22b +logA", ("lap",)), ("V22c +logA+colour", ("lap", "col0"))]:
    out[name] = {"M_Ks bins": est(G, "MKs", covs, kl, kh), "M_RP bins (reference)": est(G, "M_RP", covs, -5.0, -2.0)}
b = out["V22b +logA"]["M_Ks bins"]; r = out["V22b +logA"]["M_RP bins (reference)"]
drop = (r["beta"] - b["beta"]) / np.hypot(r["se_clboot"], b["se_clboot"])
near_field = abs(b["beta"] - (-0.687)) < 2 * np.hypot(b["se_clboot"], 0.094)
out["drop_vs_MRP_sigma"] = float(drop)
out["verdict"] = ("REFUTED" if b["beta"] / b["se_clboot"] >= 2 else
                  "SUPPORTED" if ((b["beta"] <= 0 or near_field) and drop >= 1) else "grey")
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
