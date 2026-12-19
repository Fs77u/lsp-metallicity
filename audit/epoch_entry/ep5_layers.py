"""Description of the third layer (members with score_lpv 1-2, and score>=3 ellipsoidal candidates) and of the -0.27/-0.23 difference.
Usage: python ep5_layers.py TABLE.parquet H03_SAMPLE.parquet OUT.json GALAH_LPV.parquet"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auditlib.logit import fit_logit, design, lum_bins  # noqa: E402
from auditlib.lspclass import split_fourier, classify, eq9  # noqa: E402
d = pd.read_parquet(sys.argv[1]); d["mag"] = d.gmag.astype(float); h = pd.read_parquet(sys.argv[2]); out = {}
L = pd.read_parquet(sys.argv[4]); rows = []
for sid, f, amp, arv in zip(L.source_id, L.model_phot_frequency, L.model_g_amplitude, L.model_rv_amplitude):
    P, A, _ = split_fourier(f, amp); dom, anyp, i = classify(P, A)
    rv1 = np.asarray(arv, float).ravel()[0] if arv is not None and np.size(arv) else np.nan
    rows.append((int(sid), float(dom), bool(eq9(A[i] if i >= 0 else np.nan, rv1))))
K = pd.DataFrame(rows, columns=["gaiadr3_source_id", "c_dom", "c_ell"]); d = d.drop(columns=[c for c in ("c_dom", "c_ell") if c in d]).merge(K, on="gaiadr3_source_id", how="left")
ell = d.c_ell.fillna(False).astype(bool); m3 = d.score_lpv >= 3; m12 = d.score_lpv.notna() & ~m3; nm = d.score_lpv.isna()
def b(dd, y, covs=("FE", "mag", "logn")):
    lab = lum_bins(dd.MKs.to_numpy(float), 0.25, -9.0, None, 30)
    X, n, _ = design(dd, list(covs), bins=lab); r = fit_logit(X, dd[y].to_numpy(float), n); be, se = r.coef("FE")
    return {"n": int(len(dd)), "n_pos": int(dd[y].sum()), "beta": be, "se": se}
out["layers (n, own LSP-dom fraction)"] = {k: [int(v.sum()), float(d.y[v].mean())] for k, v in
    {"score>=3 non-ELL": m3 & ~ell, "score>=3 ELL": m3 & ell, "score 1-2": m12, "not in catalogue": nm}.items()}
out["score 1-2, own labels"] = b(d[m12], "y")
out["score 1-2 + score>=3 ELL, own labels"] = b(d[m12 | (m3 & ell)], "y")
mm = d[m3 & ~ell].assign(yc=lambda x: x.c_dom.astype(float))
out["members non-ELL, catalogue labels, with G and logN"] = b(mm, "yc")
out["members non-ELL, catalogue labels, FE only"] = b(mm, "yc", ("FE",))
ids_h = set(h.gaiadr3_source_id.astype("int64")); out["overlap with Table-1 GALAH sample (1,399)"] = int(mm.gaiadr3_source_id.astype("int64").isin(ids_h).sum())
json.dump(out, open(sys.argv[3], "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
