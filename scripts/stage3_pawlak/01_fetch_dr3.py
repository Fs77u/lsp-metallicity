"""Pawlak+2023 check, step 1: DR3 metallicities and DR4 periods for the wide LPV sample.

Pawlak et al. 2023 (arXiv:2311.04314, Fig. 12) found LSP stars *more* metal rich
than non-LSP LPVs using the Gaia DR3 [Fe/H] (GSP-Phot, gaia_source.mh_gspphot).
To redo their comparison on our stars we need, per DR4 LPV (same selection as
scripts/stage3_agb/01_fetch_wide.py: score_lpv>=3, parallax_over_error>3):
  * DR4 model periods/amplitudes (for the pulsation period of LSP stars),
  * DR3 mh_gspphot, DR3 GSP-Spec mh/flags, DR3 LPV period/amplitude/C-star flag.

Output: data/pawlak_dr3.parquet
Usage:  python 01_fetch_dr3.py [k n]   (process chunk subset k of n, for parallel runs)
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.source_id, lpv.model_phot_frequency, lpv.model_g_amplitude,
       g3.mh_gspphot AS mh_gspphot_dr3, g3.teff_gspphot AS teff_gspphot_dr3,
       g3.logg_gspphot AS logg_gspphot_dr3,
       ap3.mh_gspspec AS mh_gspspec_dr3, ap3.fem_gspspec AS fem_gspspec_dr3,
       ap3.flags_gspspec AS flags_gspspec_dr3,
       v3.frequency AS freq_dr3, v3.amplitude AS amp_dr3, v3.is_cstar AS is_cstar_dr3
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr3.gaia_source AS g3 ON g3.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr3.astrophysical_parameters AS ap3 ON ap3.source_id = lpv.source_id
LEFT OUTER JOIN gaiadr3.vari_long_period_variable AS v3 ON v3.source_id = lpv.source_id
WHERE lpv.score_lpv >= 3 AND gs.parallax_over_error > 3
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""
SID_MAX = 6_917_528_997_577_384_320


def fetch(lo, hi, depth=0):
    cache = ROOT / "data" / "chunks_pawlak"
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / f"{lo}_{hi}.parquet"
    if f.exists():
        return [pd.read_parquet(f)]
    try:
        d = run(ADQL.format(lo=lo, hi=hi)).to_pandas()
    except Exception as e:
        if depth >= 7:
            raise
        print(f"  split {lo} ({str(e)[:60]})", flush=True)
        mid = (lo + hi) // 2
        return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)
    if len(d) >= 50000:
        mid = (lo + hi) // 2
        return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)
    d.columns = [c.lower() for c in d.columns]
    for c in ["flags_gspspec_dr3"]:
        d[c] = d[c].astype(str)
    d.to_parquet(f)
    return [d]


def main():
    n = 64
    edges = [SID_MAX * i // n for i in range(n)] + [SID_MAX + 1]
    k, m = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
    parts = []
    for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        if i % m == k:
            parts += fetch(lo, hi)
    if m == 1:
        df = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
        df.to_parquet(ROOT / "data" / "pawlak_dr3.parquet")
        print(f"wrote pawlak_dr3.parquet: {len(df)} rows", flush=True)


if __name__ == "__main__":
    main()
