"""Noise and sampling statistics (gaiadr4.vari_summary) for the step-1 sample.

Per band b in (g_fov, rp, bp): number of epochs used by the variability
pipeline (num_selected_b), unweighted standard deviation (std_dev_mag_b) and
std/rms(epoch error) (std_dev_over_rms_err_mag_b), so the typical per-epoch
error is std_dev_mag_b / std_dev_over_rms_err_mag_b.

Only the injection hosts need it (the completeness model uses G and
phot_g_n_obs, available for every star).

Usage:  python scripts/stage3_selection/02_fetch_vari_summary.py
Input:  data/selection_hosts.parquet (01)
Output: data/selection_hosts_vs.parquet (hosts + vari_summary columns)
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

COLS = ", ".join(f"vs.{c}_{b}" for b in ("g_fov", "rp", "bp")
                 for c in ("num_selected", "std_dev_mag", "std_dev_over_rms_err_mag"))
ADQL = f"""
SELECT vs.source_id, vs.time_duration_g_fov, vs.time_duration_rp, vs.time_duration_bp,
       vs.abbe_mag_g_fov, {COLS}
FROM gaiadr4.vari_summary AS vs
WHERE vs.source_id IN ({{ids}})
"""
CACHE = ROOT / "data" / "chunks_vs"
CHUNK = 300    # source_id IN-lists via sync TAP (~25 s each, 4 in parallel); a JOIN on ranges hit the 60 s limit


def main():
    H = pd.read_parquet(ROOT / "data" / "selection_hosts.parquet")
    ids = H.source_id.astype("int64").to_numpy()
    CACHE.mkdir(parents=True, exist_ok=True)
    from concurrent.futures import ThreadPoolExecutor

    def get(i):
        f = CACHE / f"{i}.parquet"
        for _ in range(4):
            if f.exists():
                break
            try:
                run(ADQL.format(ids=",".join(map(str, ids[i:i + CHUNK]))), sync=True).to_pandas().to_parquet(f)
            except Exception as e:  # noqa: BLE001
                print("retry", i, str(e)[:80], flush=True)
        return pd.read_parquet(f)

    with ThreadPoolExecutor(4) as ex:
        parts = list(ex.map(get, range(0, len(ids), CHUNK)))
    df = pd.concat(parts, ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    out = ROOT / "data" / "selection_hosts_vs.parquet"
    df = H.merge(df, on="source_id", how="left")
    df.to_parquet(out)
    print(f"wrote {out}: {len(df)} rows")


if __name__ == "__main__":
    main()
