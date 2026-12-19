"""Re-fit beta with each extinction variant (pre-registered in PREREGISTRATION.md).
Usage: python d03_beta.py SAMPLEDIR OUT.json   (SAMPLEDIR holds <name>.parquet from d00 and <name>_ext.parquet from d01)"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402

D = Path(sys.argv[1]); outp = sys.argv[2]
SPEC = ["apogee", "galah", "dr19"]
CFG = {"apogee": (-4.5, ()), "galah": (-4.5, ()), "dr19": (-4.5, ()), "xp": (-3.0, ("G", "lnobs"))}


def fit(dd, mcut, covs):
    dd = dd[np.isfinite(dd.MK) & (dd.MK < mcut) & np.isfinite(dd.FE)]
    if len(dd) < 50 or dd.y.nunique() < 2:
        return None
    lab = np.unique(np.digitize(dd.MK, np.arange(-9.0, mcut + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(dd, ["FE", *covs], bins=lab)
    r = fit_logit(X, dd.y.to_numpy(float), n)
    b, se = r.coef("FE")
    return {"n": int(len(dd)), "n_lsp": int(dd.y.sum()), "beta": float(b), "se": float(se), "z": float(b / se),
            "converged": bool(r.converged)}


def ivw(rs):
    rs = [r for r in rs if r]
    w = np.array([1 / r["se"] ** 2 for r in rs]); b = np.array([r["beta"] for r in rs])
    m, s = float((w * b).sum() / w.sum()), float(w.sum() ** -0.5)
    return {"beta": m, "se": s, "z": m / s, "k": len(rs)}


def mk(d, ak):
    with np.errstate(invalid="ignore", divide="ignore"):
        return d.K - np.clip(ak, 0, None) + 5 * np.log10(d.parallax / 100)


out = {"variants": {}, "subsets": {}, "diagnostics": {}}
V = {"E0 (paper)": lambda e, d: d.AK0, "IND (primary)": lambda e, d: e.AK_IND, "PL (Planck+layer)": lambda e, d: e.AK_PL,
     "TOT (full Planck column)": lambda e, d: e.AK_TOT, "Z (A_K=0)": lambda e, d: 0 * d.AK0.fillna(0),
     "IND x1.44": lambda e, d: 1.44 * e.AK_IND}
data = {}
for name in ["apogee", "galah", "dr19", "xp"]:
    if not (D / f"{name}.parquet").exists():
        continue
    d = pd.read_parquet(D / f"{name}.parquet"); e = pd.read_parquet(D / f"{name}_ext.parquet")
    d = d.merge(e, on="source_id", how="left", validate="one_to_one").reset_index(drop=True)
    data[name] = d
    mcut, covs = CFG[name]
    for vn, f in V.items():
        out["variants"].setdefault(vn, {})[name] = fit(d.assign(MK=mk(d, f(d, d))), mcut, covs)
    # same stars as the baseline
    base = np.isfinite(mk(d, d.AK0)) & (mk(d, d.AK0) < mcut)
    ind = mk(d, d.AK_IND) < mcut
    out["subsets"].setdefault("same stars, E0", {})[name] = fit(d[base & ind].assign(MK=mk(d, d.AK0)), mcut, covs)
    out["subsets"].setdefault("same stars, IND", {})[name] = fit(d[base & ind].assign(MK=mk(d, d.AK_IND)), mcut, covs)
    for cov, col in [("Edenhofer-covered (d<=2 kpc)", "AK_ED"), ("Marshall-covered", "AK_MA")]:
        c = d[np.isfinite(d[col])]
        out["subsets"].setdefault(cov + ", E0", {})[name] = fit(c.assign(MK=mk(c, c.AK0)), mcut, covs)
        out["subsets"].setdefault(cov + ", own map", {})[name] = fit(c.assign(MK=mk(c, c[col])), mcut, covs)
    s = d[base]
    dk = s.AK_IND - s.AK0
    out["diagnostics"][name] = {
        "n pre-cut": int(len(d)), "IND source counts (pre-cut)": d.IND_src.value_counts().to_dict(),
        "median AK0, AK_IND, AK_PL, AK_TOT (baseline stars)": [float(s.AK0.median()), float(s.AK_IND.median()),
                                                                float(s.AK_PL.median()), float(s.AK_TOT.median())],
        "median, rms of AK_IND - AK0": [float(dk.median()), float(np.sqrt(np.nanmean((dk - dk.median()) ** 2)))],
        "corr(AK_IND - AK0, FE)": float(np.corrcoef(dk.fillna(dk.median()), s.FE)[0, 1]),
        "median AK_IND - AK0, LSP / non-LSP": [float(dk[s.y == 1].median()), float(dk[s.y == 0].median())],
        "fraction d<=2 kpc": float((d.d_pc <= 2000).mean())}
for vn in out["variants"]:
    out["variants"][vn]["combined spectroscopic"] = ivw([out["variants"][vn].get(k) for k in SPEC])
for sn in out["subsets"]:
    rs = [out["subsets"][sn].get(k) for k in SPEC]
    if any(rs):
        out["subsets"][sn]["combined spectroscopic"] = ivw(rs)

# rule
b0, b1 = out["variants"]["E0 (paper)"], out["variants"]["IND (primary)"]
c0, c1 = b0["combined spectroscopic"], b1["combined spectroscopic"]
sh_c = abs(c1["beta"] - c0["beta"]) / c0["se"]
sh_x = abs(b1["xp"]["beta"] - b0["xp"]["beta"]) / b0["xp"]["se"] if b0.get("xp") and b1.get("xp") else np.nan
out["rule"] = {"combined z (IND)": c1["z"], "shift combined / SE0": sh_c, "shift XP / SE0": sh_x,
               "spectroscopic surveys used": [k for k in SPEC if b1.get(k)]}
if c1["z"] <= -3 and sh_c < 1 and (np.isnan(sh_x) or sh_x < 1):
    v = "extinction map does not drive the effect"
elif abs(c1["z"]) < 2 or sh_c > 2 or (not np.isnan(sh_x) and sh_x > 2):
    v = "map-sensitive"
else:
    v = "grey"
out["rule"]["verdict"] = v
json.dump(out, open(outp, "w"), indent=1, default=float)
print(json.dumps(out["rule"], indent=1, default=float))
for vn, r in out["variants"].items():
    print(vn, {k: (round(x["beta"], 3), round(x["se"], 3), x.get("n", x.get("k"))) for k, x in r.items() if x})
