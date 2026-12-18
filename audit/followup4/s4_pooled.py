"""S4 (pre-registered, PREREGISTRATION.md): separate [Fe/H] and Teff by pooling surveys.
LSP ~ (M_Ks 0.25-mag bin x survey) + [Fe/H] + Teff (Teff centred per survey).
Usage: python s4_pooled.py OUT.json APOGEE_FRESH_BUILD GALAH_H03_SAMPLE [DR19_NEW_SAMPLE]
Each sample file must give MKs, y (LSP), FE (metallicity), TEFF, and a Gaia DR3 id column."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, lum_bins  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402

parts = []
s = pd.read_parquet(sys.argv[2]); s = s[s.score_lpv >= 3]
d = base_cuts(s)
parts.append(pd.DataFrame({"sid": d.edr3_id.astype(np.int64), "MKs": d.MKs, "y": d.y, "FE": d.FE_H, "TEFF": d.TEFF, "survey": "APOGEE_DR17"}))
g = pd.read_parquet(sys.argv[3])
g = g[~g.gaiadr3_source_id.isin(parts[0].sid)]
parts.append(pd.DataFrame({"sid": g.gaiadr3_source_id.astype(np.int64), "MKs": g.MKs, "y": g.y, "FE": g.FE, "TEFF": g.teff, "survey": "GALAH_DR4"}))
if len(sys.argv) > 4:
    n = pd.read_parquet(sys.argv[4])
    n = n[~n.sid.isin(pd.concat(parts).sid)]
    parts.append(n[["sid", "MKs", "y", "FE", "TEFF"]].assign(survey="SDSSV_DR19_new"))
p = pd.concat(parts, ignore_index=True).dropna(subset=["MKs", "y", "FE", "TEFF"])
p["T100"] = (p.TEFF - p.groupby("survey").TEFF.transform("mean")) / 100


def fit(df, covs):
    cols, names = [np.ones(len(df))], ["const"]
    for sv in df.survey.unique():
        m = (df.survey == sv).to_numpy()
        lab = lum_bins(df.MKs[m].to_numpy(float), 0.25, -9.0, None, 15)
        full = np.full(len(df), -1); full[m] = lab
        for j in range(0 if sv != df.survey.unique()[0] else 1, lab.max() + 1):
            cols.append((full == j).astype(float)); names.append(f"{sv}_b{j}")
    for c in covs:
        cols.append(df[c].to_numpy(float)); names.append(c)
    r = fit_logit(np.column_stack(cols), df.y.to_numpy(float), names)
    return {c: dict(zip(["coef", "se"], r.coef(c))) for c in covs} | {"n": int(len(df)), "n_lsp": int(df.y.sum()), "converged": bool(r.converged)}


out = {"counts": p.groupby("survey").agg(n=("y", "size"), lsp=("y", "sum")).to_dict("index")}
out["[Fe/H] only"] = fit(p, ["FE"])
out["Teff only"] = fit(p, ["T100"])
r = fit(p, ["FE", "T100"]); out["[Fe/H] + Teff (main)"] = r
zf, zt = r["FE"]["coef"] / r["FE"]["se"], r["T100"]["coef"] / r["T100"]["se"]
out["verdict"] = ("both" if abs(zf) >= 2 and abs(zt) >= 2 else "metallicity dominant" if zf <= -2 and abs(zt) < 2
                  else "temperature dominant" if abs(zt) >= 2 and abs(zf) < 2 else "undetermined")
out["corr(FE, T100) within pooled sample"] = float(np.corrcoef(p.FE, p.T100)[0, 1])
# physical yardstick: Teff change per dex of [Fe/H] at fixed M_Ks (empirical, from the non-LSP stars of the pooled sample)
c0 = p[p.y == 0]
X = np.column_stack([np.ones(len(c0)), c0.FE, c0.MKs]); b = np.linalg.lstsq(X, c0.TEFF, rcond=None)[0]
out["empirical dTeff/d[Fe/H] at fixed M_Ks (K/dex, non-LSP)"] = float(b[1])
out["Teff coefficient expressed per equivalent 1 dex of [Fe/H]"] = float(r["T100"]["coef"] * b[1] / 100)
for sv in p.survey.unique():
    out[f"per survey {sv}"] = fit(p[p.survey == sv], ["FE", "T100"])
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
