"""Stage 4 (spectrum-free metallicity), step 1: Gaia DR4 neighbours of nearby LPVs for a wide-binary search.

Sample: the stage-3 LPV table (/mnt/project-files/stage3_agb/stage3_stars.parquet; DR4 LPV with LSP flags,
XGBoost [M/H], 3D-extinction A0) restricted to parallax > 0.4 mas, parallax/error > 5, outside the Magellanic Clouds.

For every LPV all DR4 sources within a projected 20,000 au (theta = 20 * parallax arcsec, capped at 80"; see THETA_PER_MAS)
with parallax > 0.5 * parallax_LPV and G < 17.65 (XP metallicities need it) are fetched
(chunks fetched before 21:40 UTC have no G cut; the matcher applies it). Cone joins exceed the anonymous 60 s TAP limit, so each
LPV's disc is covered by level-12 HEALPix pixels and fetched as source_id ranges (source_id >> 35 is the
level-12 nested pixel), ~40 LPVs per sync query. Matching (separation, parallax, proper motion) is local.

Control ('shift' mode): the same search around positions moved by +0.25 deg in Galactic longitude (same
latitude, so similar field density), keeping the LPV's parallax/PM. Pairs found there are chance alignments
and give the contamination rate of the real search.

Usage:  python 01_fetch_wb_neighbors.py [real|shift] [n_workers]
Output: data/wb/neigh_{mode}/chunk_*.csv  (not committed)
"""
from __future__ import annotations

import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import healpy as hp
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parents[2]
SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
COLS = ("g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, "
        "g.pmra_pmdec_corr, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.radial_velocity, g.radial_velocity_error")
SHIFT_DEG = 0.25
# 21:50 UTC: radius cut from 50,000 to 20,000 au (cap 200" -> 80") and level-10 -> level-12 pixels after the first
# ~140 chunks: the server was the bottleneck and the contamination test showed real pairs only at small separations.
THETA_PER_MAS, THETA_CAP, NSIDE = 20.0, 80.0, 4096


def lpv_sample() -> pd.DataFrame:
    d = pd.read_parquet("/mnt/project-files/stage3_agb/stage3_stars.parquet")
    s = d[(d.parallax > 0.4) & (d.parallax_over_error > 5) & (~d.mc)].copy()
    s["theta_as"] = np.minimum(THETA_PER_MAS * s.parallax, THETA_CAP)
    return s.sort_values("source_id").reset_index(drop=True)


def centres(s: pd.DataFrame, mode: str):
    if mode == "real":
        return s.ra.values, s.dec.values
    c = SkyCoord(l=(s.l.values + SHIFT_DEG) * u.deg, b=s.b.values * u.deg, frame="galactic").icrs
    return c.ra.deg, c.dec.deg


def query(chunk: pd.DataFrame, ra, dec) -> str:
    conds = []
    for (_, r), a, dd in zip(chunk.iterrows(), ra, dec):
        v = hp.ang2vec(a, dd, lonlat=True)
        pix = hp.query_disc(NSIDE, v, np.deg2rad(r.theta_as / 3600.0), inclusive=True, nest=True)
        for p in pix:
            p = int(p)
            conds.append(f"(g.source_id BETWEEN {p << 35} AND {((p + 1) << 35) - 1} "
                         f"AND g.parallax > {0.5 * r.parallax:.4f} AND g.phot_g_mean_mag < 17.65)")
    return f"SELECT {COLS} FROM gaiadr4.gaia_source AS g WHERE " + " OR ".join(conds)


def run_chunk(args):
    i, chunk, ra, dec, outdir = args
    f = outdir / f"chunk_{i:05d}.csv"
    if f.exists():
        return 0
    q = query(chunk, ra, dec)
    for k in range(6):
        try:
            r = requests.post(SYNC, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
            if r.status_code == 200 and not r.text.startswith("<"):
                f.write_text(r.text)
                return 1
            msg = r.text[:120]
        except requests.RequestException as e:
            msg = str(e)[:120]
        time.sleep(10 * (k + 1))
    print(f"chunk {i} failed: {msg}", flush=True)
    return 0


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "real"
    nw = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    s = lpv_sample()
    outdir = ROOT / "data" / "wb" / f"neigh_{mode}"
    outdir.mkdir(parents=True, exist_ok=True)
    s.to_parquet(ROOT / "data" / "wb" / "lpv_near.parquet")
    ra, dec = centres(s, mode)
    pd.DataFrame(dict(source_id=s.source_id, ra_c=ra, dec_c=dec)).to_csv(outdir / "centres.csv", index=False)
    n = 40
    jobs = [(i, s.iloc[a:a + n], ra[a:a + n], dec[a:a + n], outdir) for i, a in enumerate(range(0, len(s), n))]
    print(f"{mode}: {len(s)} LPVs, {len(jobs)} chunks", flush=True)
    t0 = time.time()
    done = 0
    with ThreadPoolExecutor(nw) as ex:
        for k, r in enumerate(ex.map(run_chunk, jobs)):
            done += r
            if k % 25 == 0:
                print(f"  {k}/{len(jobs)} {time.time() - t0:.0f}s", flush=True)
    print(f"done {done} new chunks in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
