"""EXPLORATORY: field analogue of T7 — stars with A_puls>0, beta without and with log A_puls, GALAH and DR19 new (no flags).
Usage: python x_field_apuls.py H03 GALAH_LPV DR19_NOFLAG LPV_CACHE OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from t_common import beta, arrays, apuls, ivw  # noqa: E402
G = pd.read_parquet(sys.argv[1]); G["PA"] = arrays(G.source_id, pd.read_parquet(sys.argv[2]))
N = pd.read_parquet(sys.argv[3]); N["PA"] = arrays(N.sid, pd.read_parquet(sys.argv[4]))
out = {}
for k, D in [("GALAH", G), ("DR19_noflag", N)]:
    D = D.copy(); D["Ap"] = [apuls(pa)[0] for pa in D.PA]; P = D[D.Ap > 0].copy(); P["lap"] = np.log10(P.Ap)
    lab = np.unique(np.digitize(P.MKs, np.arange(-9.0, -4.5 + 1e-9, 0.25)), return_inverse=True)[1]
    X = np.column_stack([pd.get_dummies(lab).to_numpy(float), P.FE.to_numpy()]); c, *_ = np.linalg.lstsq(X, P.lap.to_numpy(), rcond=None)
    out[k] = {"A_puls>0": beta(P), "A_puls>0 + log A_puls": beta(P, covs=("FE", "lap")), "dlogA_puls/dFeH": float(c[-1])}
for c in ["A_puls>0", "A_puls>0 + log A_puls"]:
    out.setdefault("combined", {})[c] = ivw([out[k][c] for k in ("GALAH", "DR19_noflag")])
Path(sys.argv[5]).write_text(json.dumps(out, indent=1)); print({k: {c: (round(v['beta'], 2), round(v['se'], 2)) if isinstance(v, dict) else round(v, 3) for c, v in x.items()} for k, x in out.items()})
