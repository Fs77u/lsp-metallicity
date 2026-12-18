"""Exploratory diagnostics (not pre-registered): why is DR19 beta (-0.74 all, -0.82 new) stronger than DR17 (-0.36)?
Rebuilds the s1 sample. Usage: python s5_diagnostics.py ASPCAP_SLIM PAYNE_SLIM DR17_FRESH STAGE3 LPV_CACHE OUT.json"""
import json, sys, runpy, io, contextlib
from pathlib import Path
import numpy as np, pandas as pd
here = Path(__file__).parent
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    ns = runpy.run_path(str(here / "s1_dr19.py"), run_name="__main__")
d, m17, beta = ns["d"], ns["m17"], ns["beta"]
out = {}
ov = d[d.in_dr17_main].merge(m17[["edr3_id", "FE_H", "MKs", "lsp_dom", "TEFF"]].rename(columns={"MKs": "MKs17", "lsp_dom": "lsp17", "TEFF": "T17"}),
                             left_on="gaia_dr3_source_id", right_on="edr3_id")
out["overlap n"] = int(len(ov))
out["overlap: DR19 FE, DR19 M_Ks"] = beta(ov)
out["overlap: DR17 FE_H, DR19 M_Ks"] = beta(ov.assign(FE=ov.FE_H.astype(float)))
out["overlap: DR17 FE_H, DR17 M_Ks"] = beta(ov.assign(FE=ov.FE_H.astype(float), MKs=ov.MKs17))
out["overlap: LSP label agreement"] = float((ov.lsp17.astype(bool) == ov.y.astype(bool)).mean())
miss = m17[~m17.edr3_id.isin(d.gaia_dr3_source_id)]
out["DR17 main stars missing from DR19 sample"] = int(len(miss))
X = m17.assign(FE=m17.FE_H, missing=~m17.edr3_id.isin(d.gaia_dr3_source_id))
out["DR17 main: beta of stars kept in DR19 sample"] = beta(X[~X.missing])
out["DR17 main: beta of stars missing from DR19 sample"] = beta(X[X.missing])
new = d[~d.in_dr17_main].copy()
new["absb"] = np.abs(np.degrees(np.arcsin(np.clip(np.sin(np.radians(new.dec)) * np.sin(np.radians(27.128)) + np.cos(np.radians(new.dec)) * np.cos(np.radians(27.128)) * np.cos(np.radians(new.ra - 192.859)), -1, 1))))
for nm, q in [("telescope apo", new.telescope.str.startswith("apo")), ("telescope lco", new.telescope.str.startswith("lco")),
              ("|b|<5", new.absb < 5), ("|b|>=5", new.absb >= 5), ("Teff>=3500", new.TEFF >= 3500), ("Teff<3500", new.TEFF < 3500),
              ("plx/err>10", new.plx / new.e_plx > 10), ("A_K from map", np.isfinite(new.A0_map)), ("A_K from E(B-V)", ~np.isfinite(new.A0_map)),
              ("[Fe/H]>-1", new.FE > -1)]:
    sub = new[q]
    out[f"new stars, {nm}"] = beta(sub) if len(sub) > 100 else {"n": int(len(sub))}
out["new vs DR17 main: medians (FE, TEFF, MKs, LSP frac)"] = {
    "new": [float(new.FE.median()), float(new.TEFF.median()), float(new.MKs.median()), float(new.y.mean()), float(new.FE.std())],
    "dr17": [float(m17.FE_H.median()), float(m17.TEFF.median()), float(m17.MKs.median()), float(m17.y.mean()), float(m17.FE_H.std())]}
json.dump(out, open(sys.argv[6], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
