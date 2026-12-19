"""EXPLORATORY: Eq.10 vs period-ratio (4-15x) LSP definitions, with and without Teff, on stars with >=2 fundamental periods,
in GALAH and DR19 new (no flags). Usage: python x_ratio_teff.py H03 GALAH_LPV DR19_NOFLAG LPV_CACHE OUT.json"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from t_common import beta, arrays  # noqa: E402
G = pd.read_parquet(sys.argv[1]).rename(columns={"teff": "TEFF"}); G["PA"] = arrays(G.source_id, pd.read_parquet(sys.argv[2]))
N = pd.read_parquet(sys.argv[3]); N["PA"] = arrays(N.sid, pd.read_parquet(sys.argv[4]))
def ratio_lsp(PA):
    P, A = PA; ok = np.isfinite(P) & np.isfinite(A); P, A = P[ok], A[ok]
    if len(P) < 2: return np.nan
    i = int(np.argmax(A)); r = P[i] / np.delete(P, i)
    return float(((r >= 4) & (r <= 15)).any())
out = {}
for k, D in [("GALAH", G), ("DR19_noflag", N)]:
    D = D.copy(); D["np"] = [int(np.isfinite(pa[0]).sum()) for pa in D.PA]; D = D[D.np >= 2]
    D["yr"] = [ratio_lsp(pa) for pa in D.PA]; D["T"] = (D.TEFF - 3800) / 100
    out[k] = {"n": int(len(D)), "Eq10": beta(D), "Eq10 +Teff": beta(D, covs=("FE", "T")),
              "ratio": beta(D, y="yr"), "ratio +Teff": beta(D, covs=("FE", "T"), y="yr")}
Path(sys.argv[5]).write_text(json.dumps(out, indent=1)); print({k: {c: (round(x['beta'], 2), round(x['se'], 2)) for c, x in v.items() if c != 'n'} for k, v in out.items()})
