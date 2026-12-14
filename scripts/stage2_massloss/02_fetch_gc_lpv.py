"""Stage 2 / mass loss, step 2: DR4 LPVs in Galactic globular clusters.

For every cluster in Vasiliev & Baumgardt (2021) (data/ext/vasiliev_baumgardt2021_gc.txt,
raw copy of GaiaTools/result.txt: centre, distance, mean PM and parallax,
velocity dispersion, rmax = radius used for membership [arcmin]) all DR4 LPVs
within rmax are fetched (no score_lpv or parallax cut here: membership is
decided in step 4 from PM and parallax).

Usage:  python scripts/stage2_massloss/02_fetch_gc_lpv.py
Output: data/gc_lpv_candidates.parquet (not committed)
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

ADQL = """
SELECT '{name}' AS cluster, lpv.source_id, lpv.score_lpv, lpv.chemical_type,
       lpv.model_phot_frequency, lpv.model_g_amplitude, lpv.model_rp_amplitude,
       lpv.model_bp_amplitude, lpv.model_rv_amplitude, lpv.model_phot_num_frequencies,
       gs.ra, gs.dec, gs.parallax, gs.parallax_error, gs.pmra, gs.pmra_error,
       gs.pmdec, gs.pmdec_error, gs.ruwe, gs.radial_velocity, gs.radial_velocity_error,
       gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.phot_g_n_obs,
       DISTANCE(POINT({ra}, {dec}), POINT(gs.ra, gs.dec)) * 60 AS r_arcmin
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.gaia_source AS gs ON gs.source_id = lpv.source_id
WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE({ra}, {dec}, {rdeg}))
"""


def read_gc_table(path=ROOT / "data" / "ext" / "vasiliev_baumgardt2021_gc.txt"):
    cols = ["name", "ra", "dec", "dist", "disterr", "vlos", "vloserr", "sigma", "rmax",
            "pmra", "pmdec", "plx", "pmra_e", "pmdec_e", "pmcorr", "plx_e"]
    return pd.read_csv(path, sep=r"\s+", comment="#", names=cols)


def main():
    gc = read_gc_table()
    cache = ROOT / "data" / "chunks_gc"
    cache.mkdir(parents=True, exist_ok=True)

    def one(r):
        f = cache / f"{r['name']}.parquet"
        if f.exists():
            return pd.read_parquet(f)
        q = ADQL.format(name=r["name"], ra=r["ra"], dec=r["dec"], rdeg=r["rmax"] / 60.0)
        for k in range(3):
            try:
                d = run(q).to_pandas()
                break
            except Exception as e:
                print(f"  {r['name']} retry {k}: {str(e)[:80]}")
        else:
            return None
        d.to_parquet(f)
        return d

    with ThreadPoolExecutor(4) as ex:
        parts = list(ex.map(one, [r for _, r in gc.iterrows()]))
    df = pd.concat([p for p in parts if p is not None], ignore_index=True)
    df.columns = [c.lower() for c in df.columns]
    out = ROOT / "data" / "gc_lpv_candidates.parquet"
    df.to_parquet(out)
    print(f"wrote {out}: {len(df)} LPVs around {df['cluster'].nunique()} clusters "
          f"({sum(p is None for p in parts)} clusters failed)")


if __name__ == "__main__":
    main()
