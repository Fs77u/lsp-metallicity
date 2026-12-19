"""PREREG2 tests C1-C4 for one light-curve table. Usage: python prereg2.py AUDIT_DIR lc.parquet prereg1_stars.parquet BAND OUT.json"""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, sys.argv[1])
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
lc, st, band, outp = sys.argv[2:6]
R = pd.read_parquet(lc); S = pd.read_parquet(st)
d = R.merge(S, on="source_id"); d = d[d.usable].copy()
d["bin"] = lum_bins(d.MKs.to_numpy(float), 0.25, -9.0, None, 15)
def beta(dd, y, boot=0):
    X, n, _ = design(dd, ["FE"], bins=dd["bin"].to_numpy()); r = fit_logit(X, dd[y].astype(float).to_numpy(), n)
    b, se = r.coef("FE"); o = {"n": int(len(dd)), "n_pos": int(dd[y].sum()), "beta": float(b), "se": float(se), "z": float(b / se)}
    if boot:
        rng = np.random.default_rng(11); bs = []
        for _ in range(boot):
            bb = dd.iloc[rng.integers(0, len(dd), len(dd))]
            try:
                X, n, _ = design(bb, ["FE"], bins=bb["bin"].to_numpy()); bs.append(fit_logit(X, bb[y].astype(float).to_numpy(), n).coef("FE")[0])
            except Exception: pass
        o["se_boot"] = float(np.std(bs, ddof=1)); o["z_boot"] = float(b / o["se_boot"])
    return o
def verdict(o): return "seen without the Gaia catalogue" if o["z"] <= -2 else ("not seen" if abs(o["z"]) < 1 else "gray")
lim, amin = (0.02, 0.03) if band == "V" else (0.01, 0.02)
d["lsp"] = d["lsp_f1.0"].astype(float)
out = {"band": band, "N usable": int(len(d)), "N variable": int(d.variable.sum()),
       "agreement with DR4 labels (catalogued stars)": pd.crosstab(d[d.E == 1].y, d[d.E == 1].lsp).to_dict()}
out["C1 P(LSP-dom | giant)"] = beta(d, "lsp", boot=300); out["C1 verdict"] = verdict(out["C1 P(LSP-dom | giant)"])
v = d[d.variable]; out["C2 P(LSP-dom | own variable)"] = beta(v, "lsp"); out["C2 verdict"] = verdict(out["C2 P(LSP-dom | own variable)"])
c3 = d[d.alim < lim].copy(); c3["lsp3"] = (c3.lsp == 1) & (c3.a_dom >= amin)
out["C3 equal sensitivity"] = beta(c3, "lsp3"); out["C3 verdict"] = verdict(out["C3 equal sensitivity"])
out["C4 not in DR4 catalogue (descriptive)"] = beta(d[d.E == 0], "lsp")
out["compare: catalogue-based P(LSP-dom LPV | giant), same stars"] = beta(d, "y")
for f in ("0.5", "2.0"): out[f"variant Eq10 f={f}"] = beta(d, f"lsp_f{f}")
out["variant period ratio 4-15"] = beta(d.assign(lr=d.lsp_ratio.astype(float)), "lr")
json.dump(out, open(outp, "w"), indent=1, default=str); print(json.dumps(out, indent=1, default=str))
