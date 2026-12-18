"""Exploratory: why do 1,076 DR17 main-sample stars drop out of the DR19 sample, and does the drop depend on LSP x [Fe/H]?
Usage: python s6_dropouts.py ASPCAP_SLIM DR17_FRESH OUT.json STAGE3_STARS"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design  # noqa: E402
from auditlib.sample import base_cuts  # noqa: E402
a = pd.read_parquet(sys.argv[1]); a = a[a.gaia_dr3_source_id > 0].sort_values("snr", ascending=False).drop_duplicates("gaia_dr3_source_id")
s = pd.read_parquet(sys.argv[2]); s = s[s.score_lpv >= 3]; m = base_cuts(s)
x = m.merge(a, left_on="edr3_id", right_on="gaia_dr3_source_id", how="left", suffixes=("", "_19"))
reason = np.select([x.gaia_dr3_source_id.isna(), x.flag_bad.fillna(True).astype(bool), x.fe_h_flags != 0, ~np.isfinite(x.fe_h),
                    x.snr < 70, ~(x.logg < 2),
                    ~x.teff.between(3200, 4500), ((x.c_h - x.o_h) > 0.2).fillna(False)],
                   ["not in DR19", "flag_bad", "fe_h_flags", "fe_h NaN", "snr<70", "logg>=2 (DR19)", "teff out (DR19)", "carbon (DR19)"], "kept*")
w = pd.read_parquet(sys.argv[4], columns=["source_id", "A0_map"]).rename(columns={"source_id": "sw"})
x = x.merge(w, left_on="edr3_id", right_on="sw", how="left")
with np.errstate(invalid="ignore", divide="ignore"):
    mk19 = x.k_mag - np.clip(0.078 * x.A0_map.fillna(0), 0, None) + 5 * np.log10(x.plx / 100)
reason = np.where((reason == "kept*") & ~((x.plx / x.e_plx > 5) & (mk19 < -4.5)), "DR3 parallax/M_Ks cut", reason)
x["reason"] = reason
out = {"reasons": x.groupby("reason").agg(n=("y", "size"), lsp_frac=("y", "mean"), feh_med=("FE_H", "median")).to_dict("index")}
x["dropped"] = (x.reason != "kept*").astype(float)
lab = np.unique(np.digitize(x.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
x["LSPxFE"] = x.y * (x.FE_H - x.FE_H.mean())
X, n, _ = design(x, ["y", "FE_H", "LSPxFE"], bins=lab); r = fit_logit(X, x.dropped.to_numpy(), n)
out["P(drop) ~ bins + LSP + [Fe/H] + LSP x [Fe/H]"] = {k: dict(zip(["coef", "se"], r.coef(k))) for k in ["y", "FE_H", "LSPxFE"]}
for rs in ["flag_bad", "teff out (DR19)", "DR3 parallax/M_Ks cut"]:
    xx = x[(x.reason == rs) | (x.reason == "kept*")].copy(); xx["dd"] = (xx.reason == rs).astype(float)
    lb = np.unique(np.digitize(xx.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X, n, _ = design(xx, ["y", "FE_H", "LSPxFE"], bins=lb); r = fit_logit(X, xx.dd.to_numpy(), n)
    out[f"P({rs}) interaction LSP x [Fe/H]"] = dict(zip(["coef", "se"], r.coef("LSPxFE")))
for rs in sorted(set(x.reason)):
    xx = x[x.reason == rs]
    if len(xx) > 100:
        lb = np.unique(np.digitize(xx.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
        X, n, _ = design(xx, ["FE_H"], bins=lb); r = fit_logit(X, xx.y.to_numpy(float), n)
        out[f"beta (DR17 FE_H) of group '{rs}'"] = dict(zip(["beta", "se"], r.coef("FE_H"))) | {"n": int(len(xx))}
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
