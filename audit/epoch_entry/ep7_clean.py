"""EP2 cuts and luminosity bands (PREREGISTRATION_EP2.md). Usage: python ep7_clean.py TABLE.parquet LCDIR_RP OUT.json"""
import json, sys, glob
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
d = pd.read_parquet(sys.argv[1]); d["mag"] = d.gmag.astype(float); out = {}
Pm = d[["P1", "P2", "P3"]].to_numpy(float); Am = d[["A1", "A2", "A3"]].to_numpy(float)
idx = np.where(np.isfinite(Am).any(1), np.nanargmax(np.where(np.isfinite(Am), Am, -np.inf), axis=1), -1)
d["Pdom"] = [Pm[j, i] if i >= 0 else np.nan for j, i in enumerate(idx)]; d["Adom"] = [Am[j, i] if i >= 0 else np.nan for j, i in enumerate(idx)]
# two-band confirmation
R = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(sys.argv[2] + "/b*.parquet"))])
conf = {}
for sid, rr in R.groupby("source_id"):
    rr = rr[np.isfinite(rr.rp_obs_time) & np.isfinite(rr.rp_flux) & (rr.rp_flux > 0) & np.isfinite(rr.rp_flux_error) & (rr.rp_flux_error > 0)]
    conf[int(sid)] = rr
ok = np.zeros(len(d), bool); ratio = np.full(len(d), np.nan); have = np.zeros(len(d), bool)
for j, (sid, y, P, A) in enumerate(zip(d.gaiadr3_source_id.astype("int64"), d.y, d.Pdom, d.Adom)):
    if y != 1 or int(sid) not in conf or len(conf[int(sid)]) < 20:
        continue
    rr = conf[int(sid)]; have[j] = True
    t = rr.rp_obs_time.to_numpy(float); m = -2.5 * np.log10(rr.rp_flux.to_numpy(float)); e = np.clip(1.0857 * rr.rp_flux_error.to_numpy(float) / rr.rp_flux.to_numpy(float), 1e-3, None)
    X = np.vstack([np.ones_like(t), np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P)]).T; w = 1 / e
    c, res, *_ = np.linalg.lstsq(X * w[:, None], m * w, rcond=None)
    chi2r = float(np.sum(((m - X @ c) * w) ** 2) / max(len(t) - 3, 1)); cov = np.linalg.inv((X * w[:, None]).T @ (X * w[:, None])) * max(chi2r, 1)
    a = float(np.hypot(c[1], c[2])); sa = float(np.sqrt((c[1] ** 2 * cov[1, 1] + c[2] ** 2 * cov[2, 2] + 2 * c[1] * c[2] * cov[1, 2]) / a ** 2)) if a > 0 else np.inf
    ratio[j] = a / A; ok[j] = (a > 3 * sa) and (0.3 <= a / A <= 1.5)
out["two-band: y=1 stars with RP epochs / confirmed"] = [int(have.sum()), int((ok & have).sum())]
out["two-band: median A_RP/A_G of confirmed"] = float(np.nanmedian(ratio[ok]))
f = 1 / d.Pdom
alias = (np.abs(f - 1 / 365.25) < 2e-4) | (np.abs(f - 2 / 365.25) < 2e-4)
long_ = d.Pdom >= 1500
d["y_2b"] = (d.y.astype(bool) & ok).astype(float)
d["y_al"] = (d.y.astype(bool) & ~alias).astype(float); d["y_pl"] = (d.y.astype(bool) & ~long_).astype(float)
d["y_clean"] = (d.y.astype(bool) & ok & ~alias & ~long_).astype(float)
nm = d.score_lpv.isna(); ruwe_ok = d.ruwe < 1.4; tok = d.teff > 3500
out["counts: alias / P>=1500 among y=1"] = [int((alias & (d.y == 1)).sum()), int((long_ & (d.y == 1)).sum())]
def b(dd, y):
    lab = lum_bins(dd.MKs.to_numpy(float), 0.25, -9.0, None, 30)
    X, n, _ = design(dd, ["FE", "mag", "logn"], bins=lab); r = fit_logit(X, dd[y].to_numpy(float), n); be, se = r.coef("FE")
    return {"n": int(len(dd)), "n_pos": int(dd[y].sum()), "beta": be, "se": se, "z": be / se, "converged": bool(r.converged)}
V = {"main": (d, "y"), "two-band": (d, "y_2b"), "alias->0": (d, "y_al"), "alias dropped": (d[~alias | (d.y == 0)], "y"),
     "P>=1500->0": (d, "y_pl"), "P>=1500 dropped": (d[~long_ | (d.y == 0)], "y"), "RUWE<1.4": (d[ruwe_ok], "y"), "Teff>3500": (d[tok], "y"),
     "clean (all cuts)": (d[ruwe_ok & tok], "y_clean")}
for k, (dd, y) in V.items():
    out[f"{k}: all giants"] = b(dd, y); out[f"{k}: non-members"] = b(dd[dd.score_lpv.isna()], y)
d["dK"] = d.MKs - (-6.92 - 0.62 * d.FE)
for name, sel in [("|dK|<0.5", d.dK.abs() < 0.5), ("dK>+0.9", d.dK > 0.9)]:
    for y, base in [("y", d), ("y_clean", d[ruwe_ok & tok])]:
        ss = base[sel.loc[base.index]]
        out[f"band {name}, {y}: all"] = b(ss, y); out[f"band {name}, {y}: non-members"] = b(ss[ss.score_lpv.isna()], y)
c = out["clean (all cuts): all giants"]
out["R1"] = ("survives the noise cuts" if c["beta"] < 0 and c["z"] <= -2 else
             ("removed by the noise cuts" if c["beta"] - 1.96 * c["se"] > -0.30 else "grey"))
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
