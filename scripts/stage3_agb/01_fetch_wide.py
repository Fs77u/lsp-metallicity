"""Stage 3 (more AGB stars), step 1: DR4 LPVs without the 3 kpc distance cut.

The stage-1 sample (parallax > 1/3 mas) holds only ~315 AGB stars with a
usable [M/H]. AGB stars are luminous, so their parallaxes stay measurable far
beyond 3 kpc: here the distance cut is dropped and only the parallax quality
cut is kept (parallax_over_error > 5, i.e. distance error < ~20 %).
The Magellanic Clouds are removed later (they fail the parallax cut anyway).

Output: data/dr4_lpv_wide.parquet (+ data/xgboost_mh_wide.parquet)
"""
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT lpv.*,
       gs.ra, gs.dec, gs.l, gs.b,
       gs.parallax, gs.parallax_error, gs.parallax_over_error, gs.ruwe,
       gs.pmra, gs.pmdec, gs.radial_velocity,
       gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag,
       gs.phot_g_n_obs,
       rvs.mh_gspspec_calib AS mh_gspspec, rvs.flags_gspspec,
       xp.mh_gspphot, xp.azero_gspphot
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs USING (source_id)
LEFT OUTER JOIN gaiadr4.ap_rvs AS rvs USING (source_id)
LEFT OUTER JOIN gaiadr4.ap_xp AS xp USING (source_id)
WHERE lpv.score_lpv >= 3
  AND gs.parallax_over_error > {poe}
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""
XGB = """
SELECT x.source_id, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
JOIN external.xgboost_table1 AS x ON x.source_id = lpv.source_id
WHERE lpv.score_lpv >= 3 AND gs.parallax_over_error > {poe}
  AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""
SID_MAX = 6_917_528_997_577_384_320
POE = 3   # fetch down to 3; the analysis applies 5 (main) and 3 (extension)


def fetch(q, tag, lo, hi, depth=0):
    cache = ROOT / "data" / f"chunks_{tag}"
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / f"{lo}_{hi}.parquet"
    if f.exists():
        return [pd.read_parquet(f)]
    try:
        d = run(q.format(poe=POE, lo=lo, hi=hi)).to_pandas()
    except Exception as e:
        if depth >= 7:
            raise
        print(f"  split {tag} {lo} ({str(e)[:60]})", flush=True)
        mid = (lo + hi) // 2
        return fetch(q, tag, lo, mid, depth + 1) + fetch(q, tag, mid, hi, depth + 1)
    if len(d) >= 50000:            # silent 50k-row truncation -> split
        mid = (lo + hi) // 2
        return fetch(q, tag, lo, mid, depth + 1) + fetch(q, tag, mid, hi, depth + 1)
    d.columns = [c.lower() for c in d.columns]
    d.to_parquet(f)
    return [d]


def main():
    n = 64
    edges = [SID_MAX * i // n for i in range(n)] + [SID_MAX + 1]
    jobs = [(ADQL, "wide", "dr4_lpv_wide.parquet"),
            (XGB, "xgbwide", "xgboost_mh_wide.parquet")]
    if len(sys.argv) > 1:          # e.g. "xgbwide" to run one part in its own process
        jobs = [j for j in jobs if j[1] == sys.argv[1]]
    for q, tag, out in jobs:
        parts = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            parts += fetch(q, tag, lo, hi)
        df = pd.concat(parts, ignore_index=True)
        df.to_parquet(ROOT / "data" / out)
        print(f"wrote {out}: {len(df)} rows", flush=True)


if __name__ == "__main__":
    main()
