"""Bulge test (request from the mixed-model thread): OGLE-III Galactic-bulge LPVs (Soszynski+2013) are an
almost single-age old population (~10 Gyr, so nearly uniform mass) with a wide metallicity spread, so the
LSP-vs-[M/H] slope there is a metallicity effect at fixed mass.
Step 1: catalogue (~/ogle/blg, from https://ogle.astrouw.edu.pl/ogle/ogle3/OIII-CVS/blg/lpv/) and Gaia DR3 red
bright sources with XGBoost [M/H] (Andrae+2023). Positional upload joins and whole level-5 pixels exceed the
anonymous 60 s limit in the bulge, so a random subset of level-7 HEALPix pixels (0.21 deg^2) that contain
OGLE LPVs is fetched by source_id range (split further on timeout), then matched locally (1 arcsec).
Output: data/bulge_lpv_xgb.parquet
"""
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from lspml.tap import run  # noqa: E402
BLG = Path("/home/user/ogle/blg")
LEVEL, NPIX = 7, 160
SHIFT = 2 ** 35 * 4 ** (12 - LEVEL)
ADQL = """SELECT x.source_id, x.mh_xgboost, x.teff_xgboost, x.logg_xgboost, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp,
 g.parallax, g.ruwe FROM gaiadr3.gaia_source g JOIN external.xgboost_table1 x ON x.source_id = g.source_id
WHERE g.source_id >= {lo} AND g.source_id < {hi} AND g.bp_rp > 1.5"""


def catalogue():
    idt = pd.read_fwf(BLG / "ident.dat", colspecs=[(0, 19), (38, 43), (45, 56), (57, 68)], header=None,
                      names=["id", "type", "ra_s", "dec_s"])
    h, m, s = [idt.ra_s.str.split(":").str[i].astype(float) for i in range(3)]
    idt["ra"] = 15 * (h + m / 60 + s / 3600)
    sg = np.where(idt.dec_s.str.startswith("-"), -1, 1)
    dd, dm, ds = [idt.dec_s.str.lstrip("+-").str.split(":").str[i].astype(float) for i in range(3)]
    idt["dec"] = sg * (dd + dm / 60 + ds / 3600)
    cols = ["id", "I", "V", "P1", "A1", "P2", "A2", "P3", "A3"]
    cat = pd.concat([pd.read_csv(BLG / f, sep=r"\s+", header=None, names=cols, na_values=["-", "-99.99", "99.999"])
                     for f in ["OSARGs.dat", "SRVs.dat", "Miras.dat"]])
    rem = pd.read_fwf(BLG / "remarks.txt", colspecs=[(0, 19), (20, 80)], header=None, names=["id", "rem"])
    out = idt[["id", "type", "ra", "dec"]].merge(cat, on="id")
    out["ell_flag"] = out.id.isin(set(rem.id[rem.rem.str.contains("ECL|ELL", na=False)]))
    return out


def fetch(lo, hi, depth=0):
    try:
        return [run(ADQL.format(lo=lo, hi=hi)).to_pandas()]
    except RuntimeError:
        if depth >= 5:
            print("give up", lo, flush=True); return []
        mid = (lo + hi) // 2
        return fetch(lo, mid, depth + 1) + fetch(mid, hi, depth + 1)


def main():
    cat = catalogue()
    hp = HEALPix(nside=2 ** LEVEL, order="nested", frame="icrs")
    cat["pix"] = hp.skycoord_to_healpix(SkyCoord(cat.ra.values * u.deg, cat.dec.values * u.deg))
    pixels = cat.pix.value_counts()
    pixels = pixels[pixels > 50].index.to_numpy()
    rng = np.random.default_rng(20261215)
    pick = rng.choice(pixels, size=min(NPIX, len(pixels)), replace=False)
    cache = ROOT / "data" / "bulge_chunks"; cache.mkdir(parents=True, exist_ok=True)

    def job(p):
        f = cache / f"{p}.parquet"
        if not f.exists():
            parts = fetch(int(p) * SHIFT, (int(p) + 1) * SHIFT)
            (pd.concat(parts) if parts else pd.DataFrame()).to_parquet(f)
            print("pix", p, flush=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(job, pick))
    g = pd.concat([pd.read_parquet(cache / f"{p}.parquet") for p in pick])
    g.columns = [c.lower() for c in g.columns]
    sub = cat[cat.pix.isin(pick)].reset_index(drop=True)
    from astropy.coordinates import match_coordinates_sky
    c1 = SkyCoord(sub.ra.values * u.deg, sub.dec.values * u.deg)
    c2 = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
    idx, sep, _ = match_coordinates_sky(c1, c2)
    ok = sep.arcsec < 1.0
    gg = g.iloc[idx].reset_index(drop=True).add_prefix("gaia_")
    sub = pd.concat([sub, gg], axis=1)
    sub.loc[~ok, gg.columns] = np.nan
    sub["sep"] = sep.arcsec
    sub.to_parquet(ROOT / "data" / "bulge_lpv_xgb.parquet")
    print(len(cat), "LPVs;", len(pick), "pixels;", len(sub), "LPVs in them; with XGBoost", sub.gaia_mh_xgboost.notna().sum())


if __name__ == "__main__":
    main()
