"""Stage 4D, step 3: DR4 LPVs around the OCCAM DR17 open clusters (APOGEE cluster [Fe/H]).

OCCAM (Myers+2022, https://data.sdss.org/sas/dr17/apogee/vac/apogee-occam/occam_cluster-DR17.fits) gives
centre (GLON, GLAT), radius [arcmin], mean PM and [Fe/H] but no distance, so the cluster parallax is the
median DR4 parallax of G<17 stars within the radius whose PM is within 0.3 mas/yr of the cluster mean.
LPVs: every DR4 LPV within 1.5 x radius (membership decided in 04).

Usage:  python 03_fetch_oc.py   (needs data/wb/occam_cluster-DR17.fits)
Output: data/wb/oc_lpv.parquet, data/wb/oc_plx.parquet
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
import astropy.units as u

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402

LPV = """SELECT '{name}' AS cluster, lpv.source_id, lpv.score_lpv, lpv.model_phot_frequency, lpv.model_g_amplitude,
 lpv.model_rv_amplitude, gs.ra, gs.dec, gs.parallax, gs.parallax_error, gs.pmra, gs.pmra_error, gs.pmdec,
 gs.pmdec_error, gs.radial_velocity, gs.radial_velocity_error, gs.phot_g_mean_mag, gs.phot_bp_mean_mag,
 gs.phot_rp_mean_mag, gs.ruwe, DISTANCE(POINT({ra},{dec}),POINT(gs.ra,gs.dec))*60 AS r_arcmin
FROM gaiadr4.vari_long_period_variable AS lpv JOIN gaiadr4.gaia_source AS gs ON gs.source_id=lpv.source_id
WHERE 1=CONTAINS(POINT(gs.ra,gs.dec),CIRCLE({ra},{dec},{r}))"""
PLX = """SELECT '{name}' AS cluster, COUNT(*) AS n, AVG(parallax) AS plx_mean, AVG(radial_velocity) AS rv_mean
FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{r})) AND phot_g_mean_mag<17
 AND parallax_over_error>5 AND ABS(pmra-({pmra}))<0.3 AND ABS(pmdec-({pmdec}))<0.3"""


def main():
    t = Table.read(ROOT / "data" / "wb" / "occam_cluster-DR17.fits").to_pandas()
    t["NAME"] = t["NAME"].str.decode("ascii") if t["NAME"].dtype == object and isinstance(t["NAME"][0], bytes) else t["NAME"]
    c = SkyCoord(l=t.GLON.values * u.deg, b=t.GLAT.values * u.deg, frame="galactic").icrs
    t["ra"], t["dec"] = c.ra.deg, c.dec.deg
    t = t[np.isfinite(t.PMRA) & np.isfinite(t.FE_H)]
    cache = ROOT / "data" / "wb" / "oc_chunks"
    cache.mkdir(parents=True, exist_ok=True)

    def one(r):
        out = []
        for tag, q in (("lpv", LPV.format(name=r.NAME, ra=r.ra, dec=r.dec, r=1.5 * r.RADIUS / 60)),
                       ("plx", PLX.format(name=r.NAME, ra=r.ra, dec=r.dec, r=r.RADIUS / 60, pmra=r.PMRA, pmdec=r.PMDEC))):
            f = cache / f"{tag}_{r.NAME}.parquet"
            if not f.exists():
                for k in range(3):
                    try:
                        run(q, sync=True).to_pandas().to_parquet(f)
                        break
                    except Exception as e:
                        print(r.NAME, tag, str(e)[:80], flush=True)
            out.append(pd.read_parquet(f) if f.exists() else None)
        return out

    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(one, [r for _, r in t.iterrows()]))
    lpv = pd.concat([a for a, b in res if a is not None and len(a)], ignore_index=True)
    plx = pd.concat([b for a, b in res if b is not None], ignore_index=True)
    lpv.columns = [x.lower() for x in lpv.columns]
    plx.columns = [x.lower() for x in plx.columns]
    lpv.to_parquet(ROOT / "data" / "wb" / "oc_lpv.parquet")
    plx.merge(t[["NAME", "ra", "dec", "RADIUS", "QUAL", "PMRA", "PMDEC", "RV", "FE_H", "FE_H_ERR", "NUM_STARS"]],
              left_on="cluster", right_on="NAME").to_parquet(ROOT / "data" / "wb" / "oc_plx.parquet")
    print(len(lpv), "LPVs around", lpv.cluster.nunique(), "clusters;", len(plx), "cluster parallaxes")


if __name__ == "__main__":
    main()
