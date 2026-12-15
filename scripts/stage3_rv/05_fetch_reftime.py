"""Fetch model_reference_time and model_rv_mean for all LSP-RV + calibration stars."""
import sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402
W = Path("/home/user/work/rv")
s = pd.read_parquet(W / "sample.parquet")
ids = s.loc[(s.has_lsp & s.k_lsp.notna()) | s.sel_mira, "source_id"].tolist()
out = []
for i in range(0, len(ids), 2000):
    q = ("SELECT source_id, model_reference_time, model_rv_mean, model_g_mean_mag FROM gaiadr4.vari_long_period_variable "
         f"WHERE source_id IN ({','.join(map(str, ids[i:i+2000]))})")
    out.append(run(q).to_pandas())
d = pd.concat(out)
d.columns = [c.lower() for c in d.columns]
d.to_parquet(W / "reftime.parquet")
print(len(d), d.describe().T)
